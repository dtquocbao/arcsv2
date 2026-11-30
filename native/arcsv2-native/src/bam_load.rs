//! BAM/CRAM → columnar Pairs SoA + take-records for softclip/split discovery.
//!
//! Uses rust-htslib (system/bundled htslib) for CRAM + multithreaded BGZF.
//! Mate pairing is always a single ordered pass over the BAM/htslib fetch
//! stream (same encounter order as Python ``samio.load_region``).
//! ``LoadConfig.threads`` sets htslib BGZF decompression threads. It must not
//! shard the chrom into rayon region fetches: that drops unmapped mates and
//! changes hanging pairs. Threads may parse a decoded batch in order
//! (`record_to_compact` only); the mate map is still filled sequentially.
//! Pending mates are a `HashMap` plus an arrival sequence, so removal is O(1).
//! Leftovers are sorted by that sequence in `finish_pending`, which is the
//! insertion order the old `IndexMap` + `shift_remove` produced.

use crate::hashutil::{lib_id, qhash};
use rust_htslib::bam::{self, record::Cigar, Read};
use std::collections::HashMap;
use std::path::Path;

pub const FLAG_UNMAPPED: u16 = 0x4;
pub const FLAG_MATE_UNMAPPED: u16 = 0x8;
pub const FLAG_REVERSE: u16 = 0x10;
pub const FLAG_SECONDARY: u16 = 0x100;
pub const FLAG_QCFAIL: u16 = 0x200;
pub const FLAG_DUP: u16 = 0x400;
pub const FLAG_SUPPLEMENTARY: u16 = 0x800;
pub const SKIP_FLAGS: u16 = FLAG_SECONDARY | FLAG_DUP | FLAG_QCFAIL | FLAG_SUPPLEMENTARY;

pub const FLAG_REVERSE1: u8 = 1 << 0;
pub const FLAG_REVERSE2: u8 = 1 << 1;
pub const FLAG_HANGING: u8 = 1 << 2;
pub const FLAG_DISTANT: u8 = 1 << 3;

/// Parsed in batches. Pairing stays sequential so threads=1 and threads>1 match.
const PARSE_CHUNK: usize = 8192;

/// Empty `rname` plus this kind means the fetched chromosome (no per-read clone).
const RNAME_FETCHED: u8 = 0;
const RNAME_STAR: u8 = 1;
const RNAME_OTHER: u8 = 2;

#[derive(Clone, Debug)]
pub struct CompactRead {
    pub qname: String,
    pub flag: u16,
    /// `RNAME_FETCHED` / `RNAME_STAR` / `RNAME_OTHER`. See `rname_text`.
    pub rname_kind: u8,
    pub rname: String,
    pub start: i64,
    pub mapq: u8,
    /// CIGAR text only when the read is a take (soft clip or SA). Otherwise empty.
    pub cigar: String,
    pub qual: String,
    pub sa: String,
    /// `None` is the default library `"lib1"`. `Some` is the LB or RG tag.
    pub rg_key: Option<String>,
    pub nm: Option<i64>,
    pub aligned: i64,
    pub query_len: i64,
    pub left_soft: i64,
    pub right_soft: i64,
    pub has_softclip: bool,
}

#[derive(Clone, Debug, Default)]
pub struct PairRow {
    pub start1: i64,
    pub end1: i64,
    pub start2: i64,
    pub end2: i64,
    pub insert: i32,
    pub mate_len: i32,
    pub qname_hash: i64,
    pub mapq1: u8,
    pub mapq2: u8,
    pub lib_id: u16,
    pub flags: u8,
}

#[derive(Clone, Debug)]
pub struct TakeRecord {
    pub qname: String,
    pub rname: String,
    pub start: i64,
    pub mapq: u8,
    pub cigar: String,
    pub reverse: bool,
    pub sa: String,
    pub qual: String,
}

#[derive(Clone, Debug)]
pub struct LoadConfig {
    pub max_pair_distance: i64,
    pub threads: usize,
    pub filter_high_nm: bool,
    pub max_nm: i64,
    pub filter_both_mates_clipped: bool,
    pub min_mapq: i64,
    pub min_mapq_softclip: i64,
    pub max_edge_span: i64,
    pub min_clipped_bases: i64,
    pub min_clipped_qual: i64,
    pub lowqual_trim_extra: i64,
}

impl Default for LoadConfig {
    fn default() -> Self {
        Self {
            max_pair_distance: 2_000_000,
            threads: 1,
            filter_high_nm: false,
            max_nm: 5,
            filter_both_mates_clipped: false,
            min_mapq: 20,
            min_mapq_softclip: 10,
            max_edge_span: 2_000_000,
            min_clipped_bases: 5,
            min_clipped_qual: 15,
            lowqual_trim_extra: 5,
        }
    }
}

#[derive(Debug)]
pub struct LoadResult {
    pub pairs: Vec<PairRow>,
    pub takes: Vec<TakeRecord>,
    pub chrom_name: String,
    pub chrom_end: i64,
    pub n_aln: u64,
    pub n_insert_stat: u64,
    /// High-water mark of the pending-mate map (after each insert).
    pub peak_pending: u64,
    /// Clips and splits derived from ``takes``, in take order.
    pub discover: crate::takes::TakeDiscover,
}

fn cigar_string(rec: &bam::Record) -> String {
    let cig = rec.cigar();
    if cig.is_empty() {
        return "*".to_string();
    }
    let mut s = String::new();
    for c in cig.iter() {
        match c {
            Cigar::Match(n)
            | Cigar::Ins(n)
            | Cigar::Del(n)
            | Cigar::RefSkip(n)
            | Cigar::SoftClip(n)
            | Cigar::HardClip(n)
            | Cigar::Pad(n)
            | Cigar::Equal(n)
            | Cigar::Diff(n) => {
                let op = match c {
                    Cigar::Match(_) => 'M',
                    Cigar::Ins(_) => 'I',
                    Cigar::Del(_) => 'D',
                    Cigar::RefSkip(_) => 'N',
                    Cigar::SoftClip(_) => 'S',
                    Cigar::HardClip(_) => 'H',
                    Cigar::Pad(_) => 'P',
                    Cigar::Equal(_) => '=',
                    Cigar::Diff(_) => 'X',
                };
                s.push_str(&n.to_string());
                s.push(op);
            }
        }
    }
    if s.is_empty() {
        "*".to_string()
    } else {
        s
    }
}

fn tag_str(rec: &bam::Record, tag: &[u8; 2]) -> Option<String> {
    use rust_htslib::bam::record::Aux;
    match rec.aux(tag) {
        Ok(Aux::String(s)) => Some(s.to_string()),
        _ => None,
    }
}

fn tag_nm(rec: &bam::Record) -> Option<i64> {
    use rust_htslib::bam::record::Aux;
    match rec.aux(b"NM") {
        Ok(Aux::U8(v)) => Some(v as i64),
        Ok(Aux::U16(v)) => Some(v as i64),
        Ok(Aux::U32(v)) => Some(v as i64),
        Ok(Aux::I8(v)) => Some(v as i64),
        Ok(Aux::I16(v)) => Some(v as i64),
        Ok(Aux::I32(v)) => Some(v as i64),
        _ => None,
    }
}

fn qual_string(rec: &bam::Record) -> String {
    let q = rec.qual();
    if q.is_empty() {
        return String::new();
    }
    let mut s = String::with_capacity(q.len());
    for &phred in q {
        s.push(char::from(phred.saturating_add(33)));
    }
    s
}

fn rname_text<'a>(read: &'a CompactRead, fetched: &'a str) -> &'a str {
    match read.rname_kind {
        RNAME_STAR => "*",
        RNAME_OTHER => read.rname.as_str(),
        _ => fetched,
    }
}

fn rg_text(read: &CompactRead) -> &str {
    match read.rg_key.as_deref() {
        Some(value) => value,
        None => "lib1",
    }
}

fn aligned_end(read: &CompactRead) -> i64 {
    read.start + read.aligned
}

fn in_window(read: &CompactRead, start: Option<i64>, end: Option<i64>) -> bool {
    if start.is_none() && end.is_none() {
        return true;
    }
    let read_end = aligned_end(read);
    if let Some(s) = start {
        if read_end <= s {
            return false;
        }
    }
    if let Some(e) = end {
        if read.start >= e {
            return false;
        }
    }
    true
}

fn on_target(
    read: &CompactRead,
    chrom: Option<&str>,
    start: Option<i64>,
    end: Option<i64>,
) -> bool {
    if read.flag & FLAG_UNMAPPED != 0 {
        return false;
    }
    if let Some(c) = chrom {
        if rname_text(read, c) != c {
            return false;
        }
    }
    in_window(read, start, end)
}

fn insert_length(a: &CompactRead, b: &CompactRead) -> Option<i64> {
    let a_rev = a.flag & FLAG_REVERSE != 0;
    let b_rev = b.flag & FLAG_REVERSE != 0;
    if a_rev == b_rev {
        return None;
    }
    let which_minus: usize = if a_rev { 0 } else { 1 };
    let which_first = 1 - which_minus;
    let which_last = 1 - which_first;
    let pair = [a, b];
    let first = pair[which_first];
    let last = pair[which_last];
    let last_end = last.start + last.aligned;
    let mut ilen = last_end - first.start;
    ilen += first.left_soft + last.right_soft;
    Some(ilen)
}

fn pair_flags(reverse1: bool, reverse2: bool, hanging: bool, distant: bool) -> u8 {
    let mut f = 0u8;
    if reverse1 {
        f |= FLAG_REVERSE1;
    }
    if reverse2 {
        f |= FLAG_REVERSE2;
    }
    if hanging {
        f |= FLAG_HANGING;
    }
    if distant {
        f |= FLAG_DISTANT;
    }
    f
}

fn push_pair_fields(
    pairs: &mut Vec<PairRow>,
    start1: i64,
    end1: i64,
    start2: i64,
    end2: i64,
    reverse1: bool,
    reverse2: bool,
    mapq1: u8,
    mapq2: u8,
    insert: i32,
    lib: u16,
    hanging: bool,
    qh: i64,
    distant: bool,
    mate_len: i32,
) {
    pairs.push(PairRow {
        start1,
        end1,
        start2,
        end2,
        insert,
        mate_len,
        qname_hash: qh,
        mapq1,
        mapq2,
        lib_id: lib,
        flags: pair_flags(reverse1, reverse2, hanging, distant),
    });
}

fn hanging_push(
    pairs: &mut Vec<PairRow>,
    anchor: &CompactRead,
    mate: &CompactRead,
    distant: bool,
) {
    let mate_unmapped = mate.flag & FLAG_UNMAPPED != 0;
    let insert = if mate_unmapped {
        0
    } else {
        match insert_length(anchor, mate) {
            Some(v) => v as i32,
            None => 0,
        }
    };
    push_pair_fields(
        pairs,
        anchor.start,
        anchor.start + anchor.aligned,
        if mate_unmapped { 0 } else { mate.start },
        if mate_unmapped {
            0
        } else {
            mate.start + mate.aligned
        },
        anchor.flag & FLAG_REVERSE != 0,
        mate.flag & FLAG_REVERSE != 0,
        anchor.mapq,
        if mate_unmapped { 0 } else { mate.mapq },
        insert,
        lib_id(rg_text(anchor)),
        true,
        qhash(&anchor.qname),
        distant,
        mate.query_len as i32,
    );
}

fn maybe_take(takes: &mut Vec<TakeRecord>, read: &CompactRead, fetched: &str) {
    if read.sa.is_empty() && !read.has_softclip {
        return;
    }
    takes.push(TakeRecord {
        qname: read.qname.clone(),
        rname: rname_text(read, fetched).to_string(),
        start: read.start,
        mapq: read.mapq,
        cigar: read.cigar.clone(),
        reverse: read.flag & FLAG_REVERSE != 0,
        sa: read.sa.clone(),
        qual: read.qual.clone(),
    });
}

struct Emitter<'a> {
    cfg: &'a LoadConfig,
    chrom: Option<&'a str>,
    start: Option<i64>,
    end: Option<i64>,
    pairs: Vec<PairRow>,
    takes: Vec<TakeRecord>,
    chrom_name: String,
    chrom_end: i64,
    n_insert_stat: u64,
}

impl<'a> Emitter<'a> {
    fn new(
        cfg: &'a LoadConfig,
        chrom: Option<&'a str>,
        start: Option<i64>,
        end: Option<i64>,
    ) -> Self {
        Self {
            cfg,
            chrom,
            start,
            end,
            pairs: Vec::new(),
            takes: Vec::new(),
            chrom_name: chrom.unwrap_or("").to_string(),
            chrom_end: 0,
            n_insert_stat: 0,
        }
    }

    /// Lifetime is the caller's chrom string, not `&self`, so the pair loop
    /// can mutate `pairs` / `takes` while this name is still in use.
    fn fetched(&self) -> &'a str {
        self.chrom.unwrap_or("")
    }

    fn note_read(&mut self, read: &CompactRead) {
        if self.chrom_name.is_empty() {
            let fetched = self.fetched();
            let name = rname_text(read, fetched).to_string();
            self.chrom_name = name;
        }
        self.chrom_end = self.chrom_end.max(aligned_end(read));
    }

    fn emit_pair(&mut self, mut a: CompactRead, mut b: CompactRead) {
        if a.flag & FLAG_REVERSE != 0 && b.flag & FLAG_REVERSE == 0 {
            std::mem::swap(&mut a, &mut b);
        }
        let ilen = insert_length(&a, &b);
        if let Some(v) = ilen {
            if v >= 0 {
                self.n_insert_stat += 1;
            }
        }
        if self.cfg.filter_both_mates_clipped && a.has_softclip && b.has_softclip {
            return;
        }
        let fetched = self.fetched();
        push_pair_fields(
            &mut self.pairs,
            a.start,
            a.start + a.aligned,
            b.start,
            b.start + b.aligned,
            a.flag & FLAG_REVERSE != 0,
            b.flag & FLAG_REVERSE != 0,
            a.mapq,
            b.mapq,
            ilen.unwrap_or(0) as i32,
            lib_id(rg_text(&a)),
            false,
            qhash(&a.qname),
            false,
            0,
        );
        maybe_take(&mut self.takes, &a, fetched);
        maybe_take(&mut self.takes, &b, fetched);
    }

    fn emit_joined(&mut self, a: CompactRead, b: CompactRead) {
        let a_ok = on_target(&a, self.chrom, self.start, self.end);
        let b_ok = on_target(&b, self.chrom, self.start, self.end);
        if !a_ok && !b_ok {
            return;
        }
        let a_unmapped = a.flag & FLAG_UNMAPPED != 0;
        let b_unmapped = b.flag & FLAG_UNMAPPED != 0;
        if a_unmapped && b_unmapped {
            return;
        }
        if a_unmapped || b_unmapped {
            let (anchor, mate) = if a_unmapped { (&b, &a) } else { (&a, &b) };
            if on_target(anchor, self.chrom, self.start, self.end) {
                let fetched = self.fetched();
                hanging_push(&mut self.pairs, anchor, mate, false);
                maybe_take(&mut self.takes, anchor, fetched);
            }
            return;
        }
        // Compare resolved reference names. Fetched-chrom reads store an empty
        // string, and an unmapped mate stores empty too; "*" vs the chrom is
        // what makes that pair distant.
        let fetched = self.fetched();
        let distant = rname_text(&a, fetched) != rname_text(&b, fetched)
            || (a.start - b.start).abs() > self.cfg.max_pair_distance;
        if distant {
            if a_ok {
                hanging_push(&mut self.pairs, &a, &b, true);
                maybe_take(&mut self.takes, &a, fetched);
            }
            if b_ok {
                hanging_push(&mut self.pairs, &b, &a, true);
                maybe_take(&mut self.takes, &b, fetched);
            }
            return;
        }
        self.emit_pair(a, b);
    }

    fn finish_pending(&mut self, leftovers: Vec<CompactRead>) {
        // `leftovers` is sorted by arrival sequence: the same order IndexMap
        // yielded after shift_remove (relative insertion order of what remains).
        // The qname was restored from the map key before this call.
        let fetched = self.fetched();
        for read in leftovers {
            if !on_target(&read, self.chrom, self.start, self.end) {
                continue;
            }
            maybe_take(&mut self.takes, &read, fetched);
            if read.flag & FLAG_MATE_UNMAPPED == 0 {
                continue;
            }
            push_pair_fields(
                &mut self.pairs,
                read.start,
                read.start + read.aligned,
                0,
                0,
                read.flag & FLAG_REVERSE != 0,
                false,
                read.mapq,
                0,
                0,
                lib_id(rg_text(&read)),
                true,
                qhash(&read.qname),
                false,
                0,
            );
        }
    }
}

/// Aligned length, query length, and soft clips from the htslib CIGAR.
///
/// Same numbers as `aligned_length` / `query_len_from_cigar` / `softclip_counts`
/// on `cigar_string`. The text is built only when a caller asks for it.
fn cigar_stats(rec: &bam::Record) -> (i64, i64, i64, i64, bool) {
    let cig = rec.cigar();
    let mut aligned = 0i64;
    let mut query_len = 0i64;
    let mut has_softclip = false;
    let mut i_left = 0usize;
    let mut left = 0i64;
    let mut passed_left = false;
    let mut idx = 0usize;
    let mut last_non_h: isize = -1;
    let mut right_n = 0i64;
    for c in cig.iter() {
        let is_h = matches!(c, Cigar::HardClip(_));
        match c {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                aligned += *n as i64;
                query_len += *n as i64;
            }
            Cigar::Del(n) | Cigar::RefSkip(n) => aligned += *n as i64,
            Cigar::Ins(n) => query_len += *n as i64,
            Cigar::SoftClip(n) => {
                query_len += *n as i64;
                has_softclip = true;
            }
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
        if !passed_left {
            if is_h {
                i_left += 1;
            } else {
                if let Cigar::SoftClip(n) = c {
                    left = *n as i64;
                }
                passed_left = true;
            }
        }
        if !is_h {
            last_non_h = idx as isize;
            right_n = if let Cigar::SoftClip(n) = c {
                *n as i64
            } else {
                0
            };
        }
        idx += 1;
    }
    let right = if last_non_h >= 0 && (last_non_h as usize) != i_left {
        right_n
    } else {
        0
    };
    (aligned, query_len, left, right, has_softclip)
}

fn rname_of(unmapped: bool, tid: i32, names: &[String], fetched: &str) -> (u8, String) {
    if unmapped || tid < 0 || tid as usize >= names.len() {
        return (RNAME_STAR, String::new());
    }
    let name = &names[tid as usize];
    if name == fetched {
        (RNAME_FETCHED, String::new())
    } else {
        (RNAME_OTHER, name.clone())
    }
}

fn target_names(header: &bam::HeaderView) -> Vec<String> {
    let n = header.target_count() as usize;
    let mut names = Vec::with_capacity(n);
    for tid in 0..n {
        names.push(String::from_utf8_lossy(header.tid2name(tid as u32)).into_owned());
    }
    names
}

fn record_to_compact(
    rec: &bam::Record,
    names: &[String],
    fetched: &str,
    max_nm: Option<i64>,
) -> Option<CompactRead> {
    let flag = rec.flags();
    if flag & SKIP_FLAGS != 0 {
        return None;
    }
    let nm = tag_nm(rec);
    if let Some(cap) = max_nm {
        if let Some(v) = nm {
            if v > cap {
                return None;
            }
        }
    }
    let unmapped = flag & FLAG_UNMAPPED != 0;
    let tid = rec.tid();
    let (rname_kind, rname) = rname_of(unmapped, tid, names, fetched);
    let start = if unmapped || rec.pos() < 0 {
        0
    } else {
        rec.pos()
    };
    let (aligned, query_len, left_soft, right_soft, has_softclip) = cigar_stats(rec);
    let sa = tag_str(rec, b"SA").unwrap_or_default();
    let cigar = if has_softclip || !sa.is_empty() {
        cigar_string(rec)
    } else {
        String::new()
    };
    let qual = if has_softclip {
        qual_string(rec)
    } else {
        String::new()
    };
    let rg_key = tag_str(rec, b"LB").or_else(|| tag_str(rec, b"RG"));
    let qname = String::from_utf8_lossy(rec.qname()).into_owned();
    Some(CompactRead {
        qname,
        flag,
        rname_kind,
        rname,
        start,
        mapq: rec.mapq(),
        cigar,
        qual,
        sa,
        rg_key,
        nm,
        aligned,
        query_len,
        left_soft,
        right_soft,
        has_softclip,
    })
}

/// One read waiting for its mate. `seq` is the insertion order.
struct PendingRead {
    seq: u64,
    read: CompactRead,
}

/// O(1) mate map. `into_ordered` restores IndexMap insertion order of what is left.
struct PendingMates {
    map: HashMap<String, PendingRead>,
    next_seq: u64,
    peak: usize,
}

impl PendingMates {
    fn new() -> Self {
        Self {
            map: HashMap::new(),
            next_seq: 0,
            peak: 0,
        }
    }

    /// Insert a qname that is not already pending.
    ///
    /// If the key is already present, keep its arrival sequence and replace the
    /// read. That matches `IndexMap::insert`, which updates the value in place.
    /// The loader only calls this for absent keys.
    fn insert(&mut self, qname: String, read: CompactRead) {
        if let Some(existing) = self.map.get_mut(&qname) {
            existing.read = read;
            return;
        }
        let seq = self.next_seq;
        self.next_seq += 1;
        self.map.insert(qname, PendingRead { seq, read });
        self.peak = self.peak.max(self.map.len());
    }

    /// Remove by qname and put the map key back on the read. O(1).
    fn take(&mut self, qname: &str) -> Option<CompactRead> {
        let (key, pending) = self.map.remove_entry(qname)?;
        let mut read = pending.read;
        read.qname = key;
        Some(read)
    }

    /// Leftovers in arrival order (IndexMap iteration after shift-removes).
    fn into_ordered(self) -> Vec<CompactRead> {
        let mut items: Vec<(u64, CompactRead)> = self
            .map
            .into_iter()
            .map(|(qn, pending)| {
                let mut read = pending.read;
                read.qname = qn;
                (pending.seq, read)
            })
            .collect();
        items.sort_by_key(|(seq, _)| *seq);
        items.into_iter().map(|(_, read)| read).collect()
    }
}

fn merge_compact(
    emitter: &mut Emitter<'_>,
    pending: &mut PendingMates,
    mut compact: CompactRead,
    n_aln: &mut u64,
) {
    emitter.note_read(&compact);
    *n_aln += 1;
    if let Some(earlier) = pending.take(compact.qname.as_str()) {
        emitter.emit_joined(earlier, compact);
    } else {
        let qn = std::mem::take(&mut compact.qname);
        pending.insert(qn, compact);
    }
}

fn ingest_batch(
    batch: &mut Vec<bam::Record>,
    emitter: &mut Emitter<'_>,
    pending: &mut PendingMates,
    names: &[String],
    fetched: &str,
    max_nm: Option<i64>,
    threads: usize,
    n_aln: &mut u64,
) {
    let parsed: Vec<Option<CompactRead>> = if threads > 1 && batch.len() > 1 {
        use rayon::prelude::*;
        batch
            .par_iter()
            .map(|rec| record_to_compact(rec, names, fetched, max_nm))
            .collect()
    } else {
        batch
            .iter()
            .map(|rec| record_to_compact(rec, names, fetched, max_nm))
            .collect()
    };
    batch.clear();
    for item in parsed {
        if let Some(compact) = item {
            merge_compact(emitter, pending, compact, n_aln);
        }
    }
}

fn open_reader(
    path: &Path,
    reference: Option<&str>,
    threads: usize,
) -> Result<bam::IndexedReader, String> {
    let mut reader = if let Some(fasta) = reference {
        // CRAM path: rust-htslib IndexedReader with reference.
        let mut r = bam::IndexedReader::from_path(path).map_err(|e| e.to_string())?;
        r.set_reference(Path::new(fasta)).map_err(|e| e.to_string())?;
        r
    } else {
        bam::IndexedReader::from_path(path).map_err(|e| e.to_string())?
    };
    if threads > 1 {
        reader.set_threads(threads).map_err(|e| e.to_string())?;
    }
    Ok(reader)
}

/// Load a BAM/CRAM region into columnar pairs.
///
/// Single ordered htslib fetch + mate-pair pass (Python stream order).
/// ``cfg.threads`` sets BGZF decompression and, above 1, parallel record
/// parsing inside each batch. The mate map is still filled in fetch order.
/// Region-sharding was removed: it cannot keep unmapped mates in BAM order.
///
/// M4: stream records into the mate map — do not buffer the whole chromosome
/// as ``Vec<CompactRead>`` (that alone was ~20 GB RSS on chr1).
pub fn load_bam_region(
    path: &str,
    chrom: Option<&str>,
    start: Option<i64>,
    end: Option<i64>,
    reference: Option<&str>,
    cfg: &LoadConfig,
) -> Result<LoadResult, String> {
    let path = Path::new(path);
    let max_nm = if cfg.filter_high_nm {
        Some(cfg.max_nm)
    } else {
        None
    };
    let bam_threads = cfg.threads.max(1);
    let mut reader = open_reader(path, reference, bam_threads)?;
    let names = target_names(reader.header());
    if let Some(c) = chrom {
        let s = start.unwrap_or(0);
        if let Some(e) = end {
            let region = format!("{}:{}-{}", c, s + 1, e);
            reader.fetch(&region).map_err(|e| e.to_string())?;
        } else {
            reader.fetch(c).map_err(|e| e.to_string())?;
        }
    } else {
        return Err("rust loader requires an explicit chromosome".into());
    }

    let fetched = chrom.unwrap_or("");
    let mut emitter = Emitter::new(cfg, chrom, start, end);
    let mut pending = PendingMates::new();
    let mut n_aln = 0u64;
    let mut batch: Vec<bam::Record> = Vec::with_capacity(PARSE_CHUNK);
    for result in reader.records() {
        batch.push(result.map_err(|e| e.to_string())?);
        if batch.len() == PARSE_CHUNK {
            ingest_batch(
                &mut batch,
                &mut emitter,
                &mut pending,
                &names,
                fetched,
                max_nm,
                bam_threads,
                &mut n_aln,
            );
        }
    }
    if !batch.is_empty() {
        ingest_batch(
            &mut batch,
            &mut emitter,
            &mut pending,
            &names,
            fetched,
            max_nm,
            bam_threads,
            &mut n_aln,
        );
    }
    let peak_pending = pending.peak as u64;
    emitter.finish_pending(pending.into_ordered());
    let discover_cfg = crate::takes::DiscoverCfg {
        min_mapq: cfg.min_mapq,
        min_mapq_softclip: cfg.min_mapq_softclip,
        max_edge_span: cfg.max_edge_span,
        min_clipped_bases: cfg.min_clipped_bases,
        min_clipped_qual: cfg.min_clipped_qual,
        lowqual_trim_extra: cfg.lowqual_trim_extra,
    };
    let discover_in: Vec<crate::takes::TakeIn<'_>> = emitter
        .takes
        .iter()
        .map(|take| crate::takes::TakeIn {
            qname: &take.qname,
            rname: &take.rname,
            start: take.start,
            mapq: take.mapq as i64,
            cigar: &take.cigar,
            reverse: take.reverse,
            sa: &take.sa,
            qual: &take.qual,
        })
        .collect();
    let discover = crate::takes::discover_takes(&discover_in, &discover_cfg);
    let mut result = LoadResult {
        pairs: emitter.pairs,
        takes: emitter.takes,
        chrom_name: emitter.chrom_name,
        chrom_end: emitter.chrom_end,
        n_aln,
        n_insert_stat: emitter.n_insert_stat,
        peak_pending,
        discover,
    };
    if result.chrom_name.is_empty() {
        result.chrom_name = chrom.unwrap_or("").to_string();
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::{
        rg_text, rname_text, CompactRead, PendingMates, RNAME_FETCHED, RNAME_OTHER, RNAME_STAR,
    };

    fn bare(kind: u8, rname: &str, rg: Option<&str>) -> CompactRead {
        CompactRead {
            qname: String::new(),
            flag: 0,
            rname_kind: kind,
            rname: rname.to_string(),
            start: 0,
            mapq: 0,
            cigar: String::new(),
            qual: String::new(),
            sa: String::new(),
            rg_key: rg.map(str::to_string),
            nm: None,
            aligned: 0,
            query_len: 0,
            left_soft: 0,
            right_soft: 0,
            has_softclip: false,
        }
    }

    #[test]
    fn fetched_chrom_and_star_do_not_share_an_empty_name() {
        let fetched = bare(RNAME_FETCHED, "", None);
        let star = bare(RNAME_STAR, "", None);
        let other = bare(RNAME_OTHER, "chr2", Some("lane"));
        assert_eq!(rname_text(&fetched, "chr1"), "chr1");
        assert_eq!(rname_text(&star, "chr1"), "*");
        assert_ne!(rname_text(&fetched, "chr1"), rname_text(&star, "chr1"));
        assert_eq!(rname_text(&other, "chr1"), "chr2");
        assert_eq!(rg_text(&fetched), "lib1");
        assert_eq!(rg_text(&other), "lane");
    }

    /// HashMap removal plus an arrival sort matches IndexMap shift_remove order.
    ///
    /// Survivors stay in the order they were inserted. A later insert lands after
    /// every earlier survivor, including ones that arrived before a removed key.
    #[test]
    fn pending_finish_order_matches_indexmap_insertion_order() {
        let mut pending = PendingMates::new();
        let mut inserted: Vec<&str> = Vec::new();
        for (i, name) in ["a", "b", "c", "d", "e", "f"].iter().enumerate() {
            let mut read = bare(RNAME_FETCHED, "", None);
            read.start = i as i64;
            pending.insert((*name).to_string(), read);
            inserted.push(*name);
        }
        assert_eq!(pending.peak, 6);
        // shift_remove of these keys leaves c, e, f in that relative order.
        assert!(pending.take("b").is_some());
        assert!(pending.take("d").is_some());
        assert!(pending.take("a").is_some());
        assert!(pending.take("missing").is_none());
        let mut read = bare(RNAME_FETCHED, "", None);
        read.start = 99;
        pending.insert("g".to_string(), read);
        inserted.push("g");
        // Peak stays at the high-water mark, not the size after removals.
        assert_eq!(pending.peak, 6);
        let removed = ["a", "b", "d"];
        let expect: Vec<&str> = inserted
            .into_iter()
            .filter(|name| !removed.contains(name))
            .collect();
        let leftovers = pending.into_ordered();
        let got: Vec<&str> = leftovers.iter().map(|read| read.qname.as_str()).collect();
        assert_eq!(got, expect);
        assert_eq!(got, vec!["c", "e", "f", "g"]);
        assert_eq!(
            leftovers.iter().map(|read| read.start).collect::<Vec<_>>(),
            vec![2, 4, 5, 99]
        );
    }
}
