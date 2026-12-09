//! Zero-unsafe biological sequence QC and columnar predicate filtering with Kani formal proofs.

#![forbid(unsafe_code)]

/// Computes exact GC content in basis points (0..=10_000) for DNA/RNA IUPAC bytes (A/C/G/T/U/N).
/// Returns `None` on empty input or any non-nucleotide byte.
pub fn gc_fraction_bps(seq: &[u8]) -> Option<u16> {
    if seq.is_empty() {
        return None;
    }
    let mut gc_count: u64 = 0;
    for &b in seq {
        match b.to_ascii_uppercase() {
            b'G' | b'C' => gc_count += 1,
            b'A' | b'T' | b'U' | b'N' => {}
            _ => return None,
        }
    }
    let bps: u64 = if seq.len() <= 400_000 {
        ((gc_count as u32) * 10_000 / (seq.len() as u32)) as u64
    } else {
        (gc_count.saturating_mul(10_000)) / (seq.len() as u64)
    };
    u16::try_from(bps).ok()
}

/// Sliding-window Phred quality filter using overflow-free integer accumulation.
/// Returns `true` iff every contiguous window of length `window` has mean quality >= `min_q`.
pub fn phred_window_pass(quals: &[u8], min_q: u8, window: usize) -> bool {
    if quals.is_empty() || window == 0 || window > quals.len() {
        return false;
    }
    let mut threshold: u64 = 0;
    let mut acc: u64 = 0;
    for &q in &quals[..window] {
        acc = acc.saturating_add(q as u64);
        threshold = threshold.saturating_add(min_q as u64);
    }
    if acc < threshold {
        return false;
    }
    for i in window..quals.len() {
        acc = acc.saturating_add(quals[i] as u64) - (quals[i - window] as u64);
        if acc < threshold {
            return false;
        }
    }
    true
}

/// Zero-allocation columnar inclusive range filter writing strictly increasing indices with
/// `lo <= values[i] <= hi` into `out`, returning the number of written indices.
pub fn filter_assay_ranges_into(values: &[i64], lo: i64, hi: i64, out: &mut [usize]) -> usize {
    if lo > hi {
        return 0;
    }
    let mut written = 0usize;
    for (idx, &v) in values.iter().enumerate() {
        if v >= lo && v <= hi && written < out.len() {
            out[written] = idx;
            written += 1;
        }
    }
    written
}

/// Columnar inclusive range filter returning strictly increasing indices with `lo <= values[i] <= hi`.
pub fn filter_assay_ranges(values: &[i64], lo: i64, hi: i64) -> Vec<usize> {
    if lo > hi {
        return Vec::new();
    }
    let mut out = vec![0usize; values.len()];
    let written = filter_assay_ranges_into(values, lo, hi, &mut out);
    out.truncate(written);
    out
}

/// Exact row-group partition pruning predicate: returns `true` iff `[min_v, max_v]` is guaranteed
/// disjoint from `[q_lo, q_hi]` (assuming `min_v <= max_v` and `q_lo <= q_hi`).
pub fn can_prune_row_group(min_v: i64, max_v: i64, q_lo: i64, q_hi: i64) -> bool {
    if min_v > max_v || q_lo > q_hi {
        return false;
    }
    max_v < q_lo || min_v > q_hi
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gc_bps_exact_cases() {
        assert_eq!(gc_fraction_bps(b""), None);
        assert_eq!(gc_fraction_bps(b"ACGT"), Some(5000));
        assert_eq!(gc_fraction_bps(b"GGCC"), Some(10000));
        assert_eq!(gc_fraction_bps(b"AAUU"), Some(0));
        assert_eq!(gc_fraction_bps(b"ACXGT"), None);
    }

    #[test]
    fn phred_window_checks_edges() {
        assert!(phred_window_pass(&[30, 35, 32, 31], 30, 2));
        assert!(!phred_window_pass(&[30, 10, 12, 35], 20, 2));
        assert!(!phred_window_pass(&[30, 30], 20, 0));
        assert!(!phred_window_pass(&[30, 30], 20, 5));
    }

    #[test]
    fn range_filter_and_pruning() {
        let vals = [10, 4500, 5200, 7000, 4800];
        assert_eq!(filter_assay_ranges(&vals, 4000, 6000), vec![1, 2, 4]);
        assert!(filter_assay_ranges(&vals, 6000, 4000).is_empty());
        assert!(can_prune_row_group(100, 300, 400, 600));
        assert!(!can_prune_row_group(100, 400, 400, 600));
    }
}

#[cfg(kani)]
mod proofs {
    use super::*;

    #[kani::proof]
    #[kani::unwind(8)]
    fn prove_gc_bps_bounded_and_panic_free() {
        let len: usize = kani::any();
        kani::assume(len <= 6);
        let buf: [u8; 6] = kani::any();
        if let Some(bps) = gc_fraction_bps(&buf[..len]) {
            assert!(bps <= 10_000);
        }
    }

    #[kani::proof]
    #[kani::unwind(8)]
    fn prove_phred_window_sound_when_all_above_threshold() {
        let len: usize = kani::any();
        let window: usize = kani::any();
        let min_q: u8 = kani::any();
        kani::assume(len >= 1 && len <= 6);
        kani::assume(window >= 1 && window <= len);
        let quals: [u8; 6] = kani::any();
        let slice = &quals[..len];
        let mut all_ge = true;
        for &q in slice {
            if q < min_q {
                all_ge = false;
            }
        }
        let passed = phred_window_pass(slice, min_q, window);
        if all_ge {
            assert!(passed);
        }
    }

    #[kani::proof]
    #[kani::unwind(6)]
    fn prove_range_filter_sound_and_complete() {
        let len: usize = kani::any();
        kani::assume(len <= 4);
        let vals: [i64; 4] = kani::any();
        let lo: i64 = kani::any();
        let hi: i64 = kani::any();
        let slice = &vals[..len];
        let mut out = [0usize; 4];
        let written = filter_assay_ranges_into(slice, lo, hi, &mut out);

        if lo > hi {
            assert_eq!(written, 0);
        } else {
            assert!(written <= len);
            let mut i = 1usize;
            while i < written {
                assert!(out[i - 1] < out[i]);
                i += 1;
            }
            let mut j = 0usize;
            while j < written {
                let idx = out[j];
                assert!(idx < len);
                assert!(slice[idx] >= lo && slice[idx] <= hi);
                j += 1;
            }
            let mut expected = 0usize;
            for &v in slice {
                if v >= lo && v <= hi {
                    expected += 1;
                }
            }
            assert_eq!(written, expected);
        }
    }

    #[kani::proof]
    fn prove_row_group_pruning_never_drops_match() {
        let min_v: i64 = kani::any();
        let max_v: i64 = kani::any();
        let x: i64 = kani::any();
        let q_lo: i64 = kani::any();
        let q_hi: i64 = kani::any();
        kani::assume(min_v <= x && x <= max_v);
        kani::assume(q_lo <= q_hi);
        if can_prune_row_group(min_v, max_v, q_lo, q_hi) {
            assert!(x < q_lo || x > q_hi);
        }
    }
}
