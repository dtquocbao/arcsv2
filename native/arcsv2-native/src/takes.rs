//! Soft clips and split hits from take-records.
//!
//! Same decisions as ``evidence.softclips_from_alignment`` and
//! ``evidence.parse_split``, in take order. Within a take, a parsed split
//! suppresses clips, and clips come out L then R.

use crate::cigar::{aligned_length, cigar_ops, softclip_counts};
use crate::hashutil::qhash;

const SPLIT_FIRST_PLUS: u8 = 0x1;
const SPLIT_SECOND_PLUS: u8 = 0x2;
const SPLIT_OVERLAP: u8 = 0x4;
const SPLIT_LEFT_FIRST: u8 = 0x8;

#[derive(Clone, Debug)]
pub struct DiscoverCfg {
    pub min_mapq: i64,
    pub min_mapq_softclip: i64,
    pub max_edge_span: i64,
    pub min_clipped_bases: i64,
    pub min_clipped_qual: i64,
    pub lowqual_trim_extra: i64,
}

impl Default for DiscoverCfg {
    fn default() -> Self {
        Self {
            min_mapq: 20,
            min_mapq_softclip: 10,
            max_edge_span: 2_000_000,
            min_clipped_bases: 5,
            min_clipped_qual: 15,
            lowqual_trim_extra: 5,
        }
    }
}

#[derive(Clone, Debug)]
pub struct TakeIn<'a> {
    pub qname: &'a str,
    pub rname: &'a str,
    pub start: i64,
    pub mapq: i64,
    pub cigar: &'a str,
    pub reverse: bool,
    pub sa: &'a str,
    pub qual: &'a str,
}

#[derive(Clone, Debug)]
pub struct SplitOut {
    pub start1: i64,
    pub end1: i64,
    pub reverse1: bool,
    pub start2: i64,
    pub end2: i64,
    pub reverse2: bool,
    pub mapq: i64,
    pub split_type: String,
    pub bp1_lo: i64,
    pub bp1_hi: i64,
    pub bp2_lo: i64,
    pub bp2_hi: i64,
    pub chrom: String,
    pub primary_start: i64,
    pub primary_reverse: bool,
    pub qname_hash: i64,
}

/// ``side`` is 0 for L and 1 for R.
#[derive(Clone, Debug)]
pub struct ClipOut {
    pub pos: i64,
    pub side: u8,
    pub mapq: i64,
    pub clipped_len: i64,
    pub aligned_start: i64,
    pub aligned_end: i64,
}

#[derive(Clone, Debug, Default)]
pub struct TakeDiscover {
    pub splits: Vec<SplitOut>,
    pub clips: Vec<ClipOut>,
}

pub fn discover_takes(takes: &[TakeIn<'_>], cfg: &DiscoverCfg) -> TakeDiscover {
    let mut out = TakeDiscover::default();
    for take in takes {
        if let Some(hit) = parse_split(take, cfg) {
            out.splits.push(hit);
            continue;
        }
        if take.sa.is_empty() && !take.cigar.contains('S') {
            continue;
        }
        softclips_from_alignment(take, cfg, &mut out.clips);
    }
    out
}

fn classify_split(first_plus: bool, second_plus: bool, overlap: bool, left_first: bool) -> Option<&'static str> {
    let flag = if first_plus == second_plus {
        u8::from(first_plus) * SPLIT_FIRST_PLUS
            + u8::from(second_plus) * SPLIT_SECOND_PLUS
            + u8::from(overlap) * SPLIT_OVERLAP
    } else {
        u8::from(first_plus) * SPLIT_FIRST_PLUS
            + u8::from(second_plus) * SPLIT_SECOND_PLUS
            + u8::from(left_first) * SPLIT_LEFT_FIRST
    };
    Some(match flag {
        0x3 => "Del+",
        0x0 => "Del-",
        0x7 => "Dup+",
        0x4 => "Dup-",
        0x9 => "InvL+",
        0x1 => "InvL-",
        0xA => "InvR+",
        0x2 => "InvR-",
        _ => return None,
    })
}

fn lowqual_run(qual: &str, extra: i64) -> (i64, i64) {
    let bytes = qual.as_bytes();
    let mut left = 0i64;
    for &ch in bytes {
        if matches!(ch, b'!' | b'"' | b'#') {
            left += 1;
        } else {
            break;
        }
    }
    let mut right = 0i64;
    for &ch in bytes.iter().rev() {
        if matches!(ch, b'!' | b'"' | b'#') {
            right += 1;
        } else {
            break;
        }
    }
    if left > 0 {
        left += extra;
    }
    if right > 0 {
        right += extra;
    }
    (left, right)
}

fn median(values: &mut [i64]) -> f64 {
    values.sort_unstable();
    let n = values.len();
    let mid = n / 2;
    if n % 2 == 1 {
        values[mid] as f64
    } else {
        (values[mid - 1] + values[mid]) as f64 / 2.0
    }
}

fn qual_values(qual: &str) -> Vec<i64> {
    if qual.is_empty() || qual == "*" {
        Vec::new()
    } else {
        qual.bytes().map(|ch| ch as i64 - 33).collect()
    }
}

/// Python slice ``values[start:stop]`` with an optional open end.
fn py_slice(values: &[i64], start: i64, stop: Option<i64>) -> Vec<i64> {
    let n = values.len() as i64;
    let mut lo = if start < 0 { n + start } else { start };
    if lo < 0 {
        lo = 0;
    }
    let mut hi = match stop {
        None => n,
        Some(stop) => {
            if stop < 0 {
                n + stop
            } else {
                stop
            }
        }
    };
    if hi < 0 {
        hi = 0;
    }
    if hi > n {
        hi = n;
    }
    if lo >= hi || lo >= n {
        return Vec::new();
    }
    values[lo as usize..hi as usize].to_vec()
}

fn softclips_from_alignment(take: &TakeIn<'_>, cfg: &DiscoverCfg, out: &mut Vec<ClipOut>) {
    if take.mapq < cfg.min_mapq_softclip {
        return;
    }
    let (left_n, right_n) = softclip_counts(take.cigar);
    if left_n == 0 && right_n == 0 {
        return;
    }
    let (low_l, low_r) = lowqual_run(take.qual, cfg.lowqual_trim_extra);
    let quals = qual_values(take.qual);
    let aligned_end = take.start + aligned_length(take.cigar);
    for (side, nclip0, low, pos) in [(0u8, left_n, low_l, take.start), (1u8, right_n, low_r, aligned_end)] {
        let mut nclip = nclip0;
        if low > 0 {
            nclip = (nclip - low).max(0);
        }
        if nclip < cfg.min_clipped_bases {
            continue;
        }
        if !quals.is_empty() {
            let window = if side == 0 {
                py_slice(&quals, low, Some(low + nclip))
            } else if low > 0 {
                py_slice(&quals, -(low + nclip), Some(-low))
            } else {
                py_slice(&quals, -nclip, None)
            };
            if !window.is_empty() {
                let mut owned = window;
                if median(&mut owned) < cfg.min_clipped_qual as f64 {
                    continue;
                }
            }
        }
        out.push(ClipOut {
            pos,
            side,
            mapq: take.mapq,
            clipped_len: nclip,
            aligned_start: take.start,
            aligned_end,
        });
    }
}

fn query_coords(cigar: &str, reverse: bool) -> Option<(i64, i64)> {
    let mut ops = cigar_ops(cigar);
    if reverse {
        ops.reverse();
    }
    let mut start = 1i64;
    let mut end = 1i64;
    let mut first = true;
    let mut seen_m = false;
    let mut pending_i = 0i64;
    for (n_u, op) in ops {
        let n = n_u as i64;
        if matches!(op, 'M' | '=' | 'X') {
            end += n + pending_i;
            pending_i = 0;
            seen_m = true;
        } else if matches!(op, 'H' | 'S') {
            if first {
                start += n;
                end += n;
            }
        } else if op == 'I' {
            if seen_m {
                pending_i = n;
            } else {
                start += n;
                end += n;
            }
        } else if matches!(op, 'D' | 'N') {
        } else {
            return None;
        }
        first = false;
    }
    if start == end {
        None
    } else {
        Some((start, end - 1))
    }
}

fn reference_positions(start: i64, cigar: &str) -> Vec<Option<i64>> {
    let mut positions = Vec::new();
    let mut reference = start;
    for (n_u, op) in cigar_ops(cigar) {
        let n = n_u as i64;
        if matches!(op, 'M' | '=' | 'X') {
            for k in 0..n {
                positions.push(Some(reference + k));
            }
            reference += n;
        } else if matches!(op, 'I' | 'S') {
            positions.extend(std::iter::repeat(None).take(n as usize));
        } else if matches!(op, 'D' | 'N') {
            reference += n;
        } else if op == 'H' {
        } else {
            return Vec::new();
        }
    }
    positions
}

fn min_not_none(values: &[Option<i64>]) -> i64 {
    match values.iter().position(|value| value.is_some()) {
        Some(index) => index as i64,
        None => -1,
    }
}

fn max_not_none(values: &[Option<i64>]) -> i64 {
    match values.iter().rposition(|value| value.is_some()) {
        Some(index) => index as i64,
        None => -1,
    }
}

fn segment_bp(
    positions: &[Option<i64>],
    reverse: bool,
    end_idx: i64,
    other_idx: i64,
    is_first: bool,
) -> Option<(i64, i64)> {
    let pair = if is_first {
        let mut start_idx = end_idx.min(other_idx - 1);
        loop {
            if start_idx >= 0 && positions.get(start_idx as usize).and_then(|v| *v).is_some() {
                break;
            }
            start_idx += 1;
            if start_idx >= positions.len() as i64 {
                return None;
            }
        }
        let end_pos = positions[end_idx as usize]?;
        let start_pos = positions[start_idx as usize]?;
        if reverse {
            (end_pos, start_pos)
        } else {
            (start_pos + 1, end_pos + 1)
        }
    } else {
        let mut last_idx = end_idx.max(other_idx + 1);
        loop {
            if last_idx < positions.len() as i64 && positions.get(last_idx as usize).and_then(|v| *v).is_some() {
                break;
            }
            last_idx -= 1;
            if last_idx < 0 {
                return None;
            }
        }
        let end_pos = positions[end_idx as usize]?;
        let last_pos = positions[last_idx as usize]?;
        if reverse {
            (last_pos + 1, end_pos + 1)
        } else {
            (end_pos, last_pos)
        }
    };
    let (lo, hi) = if pair.0 <= pair.1 {
        (pair.0, pair.1)
    } else {
        (pair.1, pair.0)
    };
    Some((lo, hi))
}

fn mapped_bases(start: i64, cigar: &str) -> i64 {
    reference_positions(start, cigar)
        .into_iter()
        .filter(|value| value.is_some())
        .count() as i64
}

fn parse_split(take: &TakeIn<'_>, cfg: &DiscoverCfg) -> Option<SplitOut> {
    if take.sa.is_empty() || take.mapq < cfg.min_mapq {
        return None;
    }
    let records: Vec<&str> = take.sa.split(';').filter(|part| !part.is_empty()).collect();
    if records.len() != 1 {
        return None;
    }
    let fields: Vec<&str> = records[0].split(',').collect();
    if fields.len() < 5 {
        return None;
    }
    let supp_chrom = fields[0];
    if supp_chrom != take.rname {
        return None;
    }
    let supp_mapq: i64 = fields[4].parse().ok()?;
    let supp_start = fields[1].parse::<i64>().ok()? - 1;
    if supp_mapq < cfg.min_mapq {
        return None;
    }
    if (supp_start - take.start).abs() > cfg.max_edge_span {
        return None;
    }
    let supp_reverse = fields[2] == "-";
    let supp_cigar = fields[3];
    let (l_start, l_cigar, l_rev, r_start, r_cigar, r_rev) = if take.start <= supp_start {
        (take.start, take.cigar, take.reverse, supp_start, supp_cigar, supp_reverse)
    } else {
        (supp_start, supp_cigar, supp_reverse, take.start, take.cigar, take.reverse)
    };
    let left_q = query_coords(l_cigar, l_rev)?;
    let right_q = query_coords(r_cigar, r_rev)?;
    if left_q.0 == right_q.0 {
        return None;
    }
    let left_first = left_q.0 < right_q.0;
    let (first_start, first_cigar, first_rev, second_start, second_cigar, second_rev) = if left_first {
        (l_start, l_cigar, l_rev, r_start, r_cigar, r_rev)
    } else {
        (r_start, r_cigar, r_rev, l_start, l_cigar, l_rev)
    };
    let first_plus = !first_rev;
    let second_plus = !second_rev;
    let first_end = first_start + aligned_length(first_cigar);
    let second_end = second_start + aligned_length(second_cigar);
    let kind = if first_plus == second_plus {
        let overlap = if first_plus {
            !(first_end < second_start)
        } else {
            !(second_end < first_start)
        };
        classify_split(first_plus, second_plus, overlap, false)?
    } else {
        classify_split(first_plus, second_plus, false, left_first)?
    };
    let mut first_pos = reference_positions(first_start, first_cigar);
    let mut second_pos = reference_positions(second_start, second_cigar);
    if first_pos.is_empty() || second_pos.is_empty() {
        return None;
    }
    if first_pos.iter().all(|value| value.is_none()) || second_pos.iter().all(|value| value.is_none()) {
        return None;
    }
    if first_rev {
        first_pos.reverse();
    }
    if second_rev {
        second_pos.reverse();
    }
    let first_end_idx = max_not_none(&first_pos);
    let second_start_idx = min_not_none(&second_pos);
    let bp_first = segment_bp(&first_pos, first_rev, first_end_idx, second_start_idx, true)?;
    let bp_second = segment_bp(&second_pos, second_rev, second_start_idx, first_end_idx, false)?;
    let (bp_left, bp_right) = if left_first {
        (bp_first, bp_second)
    } else {
        (bp_second, bp_first)
    };
    let mapped_left = mapped_bases(l_start, l_cigar);
    let mapped_right = mapped_bases(r_start, r_cigar);
    if bp_left.1 - bp_left.0 >= mapped_left || bp_right.1 - bp_right.0 >= mapped_right {
        return None;
    }
    let (bp_a, bp_b) = if bp_left.0 <= bp_right.0 {
        (bp_left, bp_right)
    } else {
        (bp_right, bp_left)
    };
    Some(SplitOut {
        start1: first_start,
        end1: first_start + aligned_length(first_cigar),
        reverse1: first_rev,
        start2: second_start,
        end2: second_start + aligned_length(second_cigar),
        reverse2: second_rev,
        mapq: take.mapq.min(supp_mapq),
        split_type: kind.to_string(),
        bp1_lo: bp_a.0,
        bp1_hi: bp_a.1,
        bp2_lo: bp_b.0,
        bp2_hi: bp_b.1,
        chrom: take.rname.to_string(),
        primary_start: take.start,
        primary_reverse: take.reverse,
        qname_hash: qhash(take.qname),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn even_median_matches_python_true_division() {
        let mut values = vec![1, 4];
        assert_eq!(median(&mut values), 2.5);
        let mut odd = vec![9, 1, 4];
        assert_eq!(median(&mut odd), 4.0);
    }

    #[test]
    fn right_clip_window_uses_python_negative_slice() {
        let quals: Vec<i64> = (0..10).collect();
        assert_eq!(py_slice(&quals, -5, None), vec![5, 6, 7, 8, 9]);
        assert_eq!(py_slice(&quals, -8, Some(-3)), vec![2, 3, 4, 5, 6]);
    }
}
