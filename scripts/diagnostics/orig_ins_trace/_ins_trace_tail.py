"""Injected into the runtime copy of arcsv/sv_inference.py by trace.patch.

Kept here so the patch stays a diff against upstream. The class is appended
verbatim; do not import it from ARC-SV2.
"""


class _InsTrace(object):
    def __init__(self, chrom):
        import os

        self.chrom = chrom or ""
        self.dir = os.environ.get("ARCSV_TRACE_INS") or ""
        self.active = bool(self.dir)
        self.windows = []
        self._bp = None
        self._ins = None
        self._locus = None
        self._sizes = []
        if not self.active:
            return
        os.makedirs(self.dir, exist_ok=True)
        raw = os.environ.get("ARCSV_TRACE_WINDOWS") or ""
        for piece in raw.split(","):
            item = piece.strip()
            if ":" not in item:
                continue
            name, span = item.split(":", 1)
            left, right = span.split("-", 1)
            a, b = int(left), int(right)
            if b < a:
                a, b = b, a
            self.windows.append((name, a, b))
        self._bp = self._open("bp.tsv", _BP_HEADER, append=True)

    def close(self):
        for handle in (self._bp, self._ins, self._locus):
            if handle is not None:
                handle.close()

    def _open(self, name, header, append=False):
        import os

        path = os.path.join(self.dir, name)
        exists = os.path.exists(path) and os.path.getsize(path) > 0
        mode = "a" if append and exists else "w"
        handle = open(path, mode)
        if mode == "w":
            handle.write(header + "\n")
        return handle

    def _hit_pos(self, pos):
        for name, left, right in self.windows:
            if name == self.chrom and left <= pos <= right:
                return True
        return False

    def _hit_span(self, start, end):
        if end < start:
            start, end = end, start
        for name, left, right in self.windows:
            if name == self.chrom and start <= right and end >= left:
                return True
        return False

    def _quantiles(self, cdfs):
        q01, q99 = [], []
        for cdf in cdfs:
            i = 0
            while cdf(i) < 0.01 and i < 1000000:
                i += 1
            q01.append(str(i))
            j = i
            while cdf(j) < 0.99 and j < 1000000:
                j += 1
            q99.append(str(j))
        return ",".join(q01) if q01 else "NA", ",".join(q99) if q99 else "NA"

    def boundary(
        self,
        blocks,
        b,
        ins_bp,
        tested,
        lower,
        upper,
        width,
        edges,
        total_reads,
        ref_ll,
        sizes,
        hom,
        het,
        insertion_len,
        cdfs,
    ):
        if not self.active:
            return
        end = blocks[b].end
        interval = ins_bp.interval
        start_i, end_i = interval[0], interval[1]
        if not (
            self._hit_pos(end)
            or self._hit_pos(start_i)
            or self._hit_span(start_i, end_i)
        ):
            return
        pe = ",".join(sorted({item[1] for item in ins_bp.pe})) or "NA"
        n_split = len(ins_bp.splits) if ins_bp.splits is not None else 0
        self._bp.write(
            "\t".join(
                [
                    "bp",
                    self.chrom,
                    str(start_i),
                    str(end_i),
                    str(ins_bp.supp_clip_left),
                    str(ins_bp.supp_clip_right),
                    str(n_split),
                    str(ins_bp.supp_clip_left + ins_bp.supp_clip_right),
                    pe,
                    "NA",
                    "1" if tested else "0",
                    str(b),
                    str(end),
                    "NA",
                    "NA",
                ]
            )
            + "\n"
        )
        self._bp.flush()
        if not tested:
            return
        if self._ins is None:
            self._sizes = [int(size) for size in sizes]
            parts = [
                "chrom",
                "bp_start",
                "bp_end",
                "after",
                "block_start",
                "block_end",
                "first",
                "last",
                "window_start",
                "window_end",
                "width",
                "q_low",
                "q_high",
                "n_reads",
                "n_edges",
                "n_edges_both_in",
                "n_reads_both_in",
                "ref_ll",
            ]
            for size in self._sizes:
                parts.append("hom_%s" % size)
                parts.append("het_%s" % size)
            parts.extend(
                [
                    "chosen",
                    "q99",
                    "width_q99",
                    "ref_ll_q99",
                    "best_q99",
                    "chosen_q99",
                    "ref_ll_both",
                    "best_both",
                    "chosen_both",
                    "ref_ll_both_q99",
                    "best_both_q99",
                    "chosen_both_q99",
                ]
            )
            self._ins = self._open("ins_test.tsv", "\t".join(parts))
        q_low, q_high = self._quantiles(cdfs)
        n_edges = 0 if edges is None else len(edges)
        n_reads = 0 if total_reads is None else int(total_reads)
        window_start = blocks[lower].start if lower < len(blocks) else "NA"
        window_end = blocks[upper - 1].end if upper > lower else "NA"
        fields = [
            self.chrom,
            str(start_i),
            str(end_i),
            str(b),
            str(blocks[b].start),
            str(end),
            str(lower),
            str(upper),
            str(window_start),
            str(window_end),
            str(width),
            q_low,
            q_high,
            str(n_reads),
            str(n_edges),
            str(n_edges),
            str(n_reads),
            "NA" if ref_ll is None else "%.6f" % ref_ll,
        ]
        hom = hom or []
        het = het or []
        for i in range(len(self._sizes)):
            fields.append("NA" if i >= len(hom) else "%.6f" % hom[i])
            fields.append("NA" if i >= len(het) else "%.6f" % het[i])
        fields.append(str(int(insertion_len)))
        fields.extend(["NA"] * 11)
        self._ins.write("\t".join(fields) + "\n")
        self._ins.flush()

    def locus(
        self,
        blocks,
        start,
        end,
        insertion_len,
        discarded,
        reason,
        n_paths,
        chosen,
        score,
        written,
    ):
        if not self.active:
            return
        if start >= len(blocks) or end >= len(blocks):
            return
        start_bp = blocks[start].start
        end_bp = blocks[end].end
        if not self._hit_span(start_bp, end_bp):
            return
        has_ins = False
        for b in range(start, end):
            if b < len(insertion_len) and insertion_len[b] > 0:
                has_ins = True
                break
            if b < len(blocks) and getattr(blocks[b], "is_de_novo", False):
                has_ins = True
                break
        if not has_ins and not getattr(blocks[end], "is_de_novo", False):
            return
        if self._locus is None:
            self._locus = self._open(
                "locus.tsv",
                "chrom\tstart\tend\tstart_bp\tend_bp\tdiscarded\treason\t"
                "n_paths\tchosen_path\tscore_vs_ref\twritten",
            )
        if score is None or score == "NA":
            score_txt = "NA"
        else:
            score_txt = "%.2f" % score
        self._locus.write(
            "\t".join(
                [
                    self.chrom,
                    str(start),
                    str(end),
                    str(start_bp),
                    str(end_bp),
                    "1" if discarded else "0",
                    reason or "NA",
                    str(n_paths),
                    chosen or "NA",
                    score_txt,
                    "1" if written else "0",
                ]
            )
            + "\n"
        )
        self._locus.flush()


_BP_HEADER = (
    "kind\tchrom\tstart\tend\tn_clip_left\tn_clip_right\tn_split\t"
    "n_softclip\tdrp_types\tclip_pos\tcandidate\tafter\tblock_end\tside\tn_reads"
)
