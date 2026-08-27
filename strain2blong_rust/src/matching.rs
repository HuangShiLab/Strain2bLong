//! Banded Levenshtein edit distance and Myers bit-parallel exact distance.

/// Banded Levenshtein distance. Returns max_d+1 if distance exceeds max_d.
pub fn edit_distance_banded(a: &[u8], b: &[u8], max_d: usize) -> usize {
    let la = a.len();
    let lb = b.len();
    if la.abs_diff(lb) > max_d {
        return max_d + 1;
    }
    let inf = max_d + 1;
    let mut prev: Vec<usize> = (0..=lb).collect();
    for i in 1..=la {
        let lo = (i.saturating_sub(max_d)).max(1);
        let hi = (i + max_d).min(lb);
        let mut cur = vec![inf; lb + 1];
        if lo == 1 {
            cur[0] = i;
        }
        let ai = a[i - 1];
        for j in lo..=hi {
            let cost = if ai == b[j - 1] { 0 } else { 1 };
            let mut v = prev[j] + 1;
            if cur[j - 1] + 1 < v {
                v = cur[j - 1] + 1;
            }
            if prev[j - 1] + cost < v {
                v = prev[j - 1] + cost;
            }
            cur[j] = v;
        }
        if cur[lo..=hi].iter().min().unwrap_or(&inf) > &max_d {
            return inf;
        }
        prev = cur;
    }
    prev[lb]
}

/// Myers bit-parallel exact Levenshtein distance for short sequences.
/// Falls back to the banded DP when the pattern exceeds 64 bases.
/// Returns max_d+1 if the true distance exceeds max_d.
pub fn myers_distance(a: &[u8], b: &[u8], max_d: usize) -> usize {
    let la = a.len();
    let lb = b.len();
    if la.abs_diff(lb) > max_d {
        return max_d + 1;
    }
    if la == 0 {
        return lb.min(max_d + 1);
    }
    if lb == 0 {
        return la.min(max_d + 1);
    }
    if la > 64 {
        return edit_distance_banded(a, b, max_d);
    }

    let mut peq = [0u64; 256];
    for (i, &c) in a.iter().enumerate() {
        peq[c as usize] |= 1u64 << i;
    }

    let mut vp: u64 = (1u64 << la) - 1;
    let mut vn: u64 = 0;
    let mut score = la;
    let top_bit = 1u64 << (la - 1);

    for &c in b {
        let x = peq[c as usize] | vn;
        let d0 = ((vp + (x & vp)) ^ vp) | x;
        let hn = vp & d0;
        let hp = vn | !(vp | d0);
        let x_shift = (hp << 1) | 1;
        vn = x_shift & d0;
        vp = (hn << 1) | !(x_shift | d0);
        if hp & top_bit != 0 {
            score += 1;
        } else if hn & top_bit != 0 {
            score -= 1;
        }
    }

    if score > max_d {
        max_d + 1
    } else {
        score
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_basic() {
        assert_eq!(edit_distance_banded(b"AAAA", b"AAAA", 3), 0);
        assert_eq!(edit_distance_banded(b"AAAA", b"AATA", 3), 1);
        assert_eq!(edit_distance_banded(b"AAAA", b"AAA", 3), 1);
        assert_eq!(edit_distance_banded(b"AAAA", b"TTTT", 3), 4);
    }

    #[test]
    fn test_band_limit() {
        assert_eq!(edit_distance_banded(&vec![b'A'; 32], &vec![b'T'; 32], 6), 7);
    }

    #[test]
    fn test_myers_agrees_with_banded() {
        let cases: Vec<(Vec<u8>, Vec<u8>, usize)> = vec![
            (b"AAAA".to_vec(), b"AAAA".to_vec(), 3),
            (b"AAAA".to_vec(), b"AATA".to_vec(), 3),
            (b"AAAA".to_vec(), b"AAA".to_vec(), 3),
            (b"AAAA".to_vec(), b"TTTT".to_vec(), 4),
            (vec![b'A'; 32], vec![b'T'; 32], 6),
            (b"ACGTACGT".to_vec(), b"ACGTACGA".to_vec(), 3),
            (b"ACGT".to_vec(), b"ACG".to_vec(), 3),
            (b"ACGT".to_vec(), b"ACGTT".to_vec(), 3),
            (b"AGCT".to_vec(), b"AGT".to_vec(), 3),
        ];
        for (a, b, max_d) in cases {
            let expected = edit_distance_banded(&a, &b, max_d);
            let got = myers_distance(&a, &b, max_d);
            assert_eq!(got, expected, "a={:?} b={:?} max_d={}", a, b, max_d);
        }
    }

    #[test]
    fn test_myers_random_short() {
        let bases = b"ACGT";
        let mut rng = 12345u64;
        for _ in 0..200 {
            let len_a = 10 + (rng % 23) as usize;
            rng = rng.wrapping_mul(1103515245).wrapping_add(12345);
            let len_b = 10 + (rng % 23) as usize;
            let a: Vec<u8> = (0..len_a)
                .map(|_| {
                    rng = rng.wrapping_mul(1103515245).wrapping_add(12345);
                    bases[(rng % 4) as usize]
                })
                .collect();
            let b: Vec<u8> = (0..len_b)
                .map(|_| {
                    rng = rng.wrapping_mul(1103515245).wrapping_add(12345);
                    bases[(rng % 4) as usize]
                })
                .collect();
            for max_d in [3, 6, 9] {
                let expected = edit_distance_banded(&a, &b, max_d);
                let got = myers_distance(&a, &b, max_d);
                assert_eq!(
                    got, expected,
                    "a={:?} b={:?} max_d={}",
                    String::from_utf8_lossy(&a),
                    String::from_utf8_lossy(&b),
                    max_d
                );
            }
        }
    }
}
