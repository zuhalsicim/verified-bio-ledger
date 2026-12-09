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
    let len = seq.len() as u64;
    let bps = (gc_count.saturating_mul(10_000)) / len;
    u16::try_from(bps).ok()
}

/// Sliding-window Phred quality filter using overflow-free integer accumulation.
/// Returns `true` iff every contiguous window of length `window` has mean quality >= `min_q`.
pub fn phred_window_pass(quals: &[u8], min_q: u8, window: usize) -> bool {
    if quals.is_empty() || window == 0 || window > quals.len() {
        return false;
    }
    let threshold: u64 = (min_q as u64).saturating_mul(window as u64);
    let mut acc: u64 = 0;
    for &q in &quals[..window] {
        acc = acc.saturating_add(q as u64);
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

/// Columnar inclusive range filter returning strictly increasing indices with `lo <= values[i] <= hi`.
pub fn filter_assay_ranges(values: &[i64], lo: i64, hi: i64) -> Vec<usize> {
    if lo > hi {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(values.len());
    for (idx, &v) in values.iter().enumerate() {
        if v >= lo && v <= hi {
            out.push(idx);
        }
    }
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
    #[kani::unwind(18)]
    fn prove_gc_bps_bounded_and_panic_free() {
        let len: usize = kani::any();
        kani::assume(len <= 16);
        let buf: [u8; 16] = kani::any();
        if let Some(bps) = gc_fraction_bps(&buf[..len]) {
            assert!(bps <= 10_000);
        }
    }

    #[kani::proof]
    #[kani::unwind(18)]
    fn prove_phred_window_sound_when_all_above_threshold() {
        let len: usize = kani::any();
        let window: usize = kani::any();
        let min_q: u8 = kani::any();
        kani::assume(len >= 1 && len <= 12);
        kani::assume(window >= 1 && window <= len);
        let quals: [u8; 12] = kani::any();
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
    #[kani::unwind(10)]
    fn prove_range_filter_sound_and_complete() {
        let len: usize = kani::any();
        kani::assume(len <= 8);
        let vals: [i64; 8] = kani::any();
        let lo: i64 = kani::any();
        let hi: i64 = kani::any();
        let slice = &vals[..len];
        let idxs = filter_assay_ranges(slice, lo, hi);

        if lo > hi {
            assert!(idxs.is_empty());
        } else {
            for w in idxs.windows(2) {
                assert!(w[0] < w[1]);
            }
            for &idx in &idxs {
                assert!(idx < len);
                assert!(slice[idx] >= lo && slice[idx] <= hi);
            }
            let mut expected = 0usize;
            for &v in slice {
                if v >= lo && v <= hi {
                    expected += 1;
                }
            }
            assert_eq!(idxs.len(), expected);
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
