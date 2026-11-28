//! The protein distance's SIMD kernels, x86-64 only.
//!
//! * `gather`: the exact table gathered eight sites at a time with AVX2
//!   and summed in eight single-precision lanes, the order the portable
//!   loop uses too, so a machine without AVX2 computes the same bits. A
//!   sixteen-lane AVX-512 gather was measured and was slower.
//! * `classes`: the sixteen-class kernel. A pair of classes becomes an
//!   index below 128 whose high bits select one of eight 16-byte tables
//!   and whose low bits drive `pshufb`; equal classes take a diagonal
//!   table; the bytes are summed with `psadbw` into 64-bit lanes. On AVX2
//!   32 sites go per step, on SSSE3 16.
#![allow(unsafe_code)]

use super::protein::{finish, ClassTable, TRI};
use std::arch::x86_64::*;

/// The gather kernel's result, or `None` where the machine has no AVX2.
#[inline]
pub(crate) fn gather(sa: &[u8], sb: &[u8], table: &[f32]) -> Option<(f32, u32)> {
    if is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 was detected at run time.
        Some(unsafe { gather_avx2(sa, sb, table) })
    } else {
        None
    }
}

/// The sixteen-class kernel's result, or `None` where the machine has no
/// SSSE3. The rows must be a multiple of 32 long.
#[inline]
pub(crate) fn classes(ca: &[u8], cb: &[u8], t: &ClassTable) -> Option<(u64, u32)> {
    if is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 was detected at run time.
        Some(unsafe { classes_avx2(ca, cb, t) })
    } else if is_x86_feature_detected!("ssse3") {
        // SAFETY: SSSE3 was detected at run time.
        Some(unsafe { classes_ssse3(ca, cb, t) })
    } else {
        None
    }
}

/// # Safety
/// The machine must have AVX2.
#[target_feature(enable = "avx2")]
unsafe fn gather_avx2(sa: &[u8], sb: &[u8], table: &[f32]) -> (f32, u32) {
    debug_assert_eq!(sa.len(), sb.len());
    debug_assert_eq!(table.len(), 21 * 21);
    let n = sa.len();
    let main = n - n % 8;
    let other = _mm256_set1_epi32(20);
    let stride = _mm256_set1_epi32(21);
    let mut acc = _mm256_setzero_ps();
    let mut gaps = 0u32;
    let mut i = 0;
    while i < main {
        let x = _mm256_cvtepu8_epi32(_mm_loadl_epi64(sa.as_ptr().add(i) as *const __m128i));
        let y = _mm256_cvtepu8_epi32(_mm_loadl_epi64(sb.as_ptr().add(i) as *const __m128i));
        let idx = _mm256_add_epi32(_mm256_mullo_epi32(x, stride), y);
        acc = _mm256_add_ps(acc, _mm256_i32gather_ps::<4>(table.as_ptr(), idx));
        let gap = _mm256_or_si256(_mm256_cmpeq_epi32(x, other), _mm256_cmpeq_epi32(y, other));
        gaps += (_mm256_movemask_ps(_mm256_castsi256_ps(gap)) as u32).count_ones();
        i += 8;
    }
    let mut lanes = [0f32; 8];
    _mm256_storeu_ps(lanes.as_mut_ptr(), acc);
    finish(lanes, gaps, main, sa, sb, table)
}

/// # Safety
/// The machine must have SSSE3.
#[target_feature(enable = "ssse3")]
unsafe fn classes_ssse3(ca: &[u8], cb: &[u8], t: &ClassTable) -> (u64, u32) {
    debug_assert_eq!(ca.len(), cb.len());
    debug_assert_eq!(ca.len() % 16, 0);
    let zero = _mm_setzero_si128();
    let nibble = _mm_set1_epi8(0x0F);
    let tri = _mm_loadu_si128(TRI.as_ptr() as *const __m128i);
    let mut tables = [zero; 8];
    for (k, table) in tables.iter_mut().enumerate() {
        *table = _mm_loadu_si128(t.off.as_ptr().add(16 * k) as *const __m128i);
    }
    let diag = _mm_loadu_si128(t.diag.as_ptr() as *const __m128i);
    let mut sum = zero;
    let mut sites = 0u32;
    for i in (0..ca.len()).step_by(16) {
        let x = _mm_loadu_si128(ca.as_ptr().add(i) as *const __m128i);
        let y = _mm_loadu_si128(cb.as_ptr().add(i) as *const __m128i);
        // 0xFF where either byte has its high bit set: a gap on either side
        let gap = _mm_cmplt_epi8(_mm_or_si128(x, y), zero);
        let eq = _mm_cmpeq_epi8(x, y);
        let mn = _mm_and_si128(_mm_min_epu8(x, y), nibble);
        let mx = _mm_and_si128(_mm_max_epu8(x, y), nibble);
        let idx = _mm_add_epi8(_mm_shuffle_epi8(tri, mn), mx);
        let hi = _mm_and_si128(_mm_srli_epi16(idx, 4), nibble);
        let lo = _mm_and_si128(idx, nibble);
        let mut acc = zero;
        for (k, table) in tables.iter().enumerate() {
            let m = _mm_cmpeq_epi8(hi, _mm_set1_epi8(k as i8));
            acc = _mm_or_si128(acc, _mm_and_si128(m, _mm_shuffle_epi8(*table, lo)));
        }
        let d = _mm_and_si128(eq, _mm_shuffle_epi8(diag, mn));
        acc = _mm_or_si128(_mm_andnot_si128(eq, acc), d);
        acc = _mm_andnot_si128(gap, acc);
        sum = _mm_add_epi64(sum, _mm_sad_epu8(acc, zero));
        sites += 16 - (_mm_movemask_epi8(gap) as u32).count_ones();
    }
    let mut out = [0u64; 2];
    _mm_storeu_si128(out.as_mut_ptr() as *mut __m128i, sum);
    (out[0] + out[1], sites)
}

/// The same on 256-bit vectors; `pshufb` and the compares stay inside
/// 128-bit lanes, so the tables are the same 16 bytes in both halves.
///
/// # Safety
/// The machine must have AVX2.
#[target_feature(enable = "avx2")]
unsafe fn classes_avx2(ca: &[u8], cb: &[u8], t: &ClassTable) -> (u64, u32) {
    debug_assert_eq!(ca.len(), cb.len());
    debug_assert_eq!(ca.len() % 32, 0);
    let zero = _mm256_setzero_si256();
    let nibble = _mm256_set1_epi8(0x0F);
    let tri = _mm256_broadcastsi128_si256(_mm_loadu_si128(TRI.as_ptr() as *const __m128i));
    let mut tables = [zero; 8];
    for (k, table) in tables.iter_mut().enumerate() {
        *table = _mm256_broadcastsi128_si256(_mm_loadu_si128(t.off.as_ptr().add(16 * k) as *const __m128i));
    }
    let diag = _mm256_broadcastsi128_si256(_mm_loadu_si128(t.diag.as_ptr() as *const __m128i));
    let mut sum = zero;
    let mut sites = 0u32;
    for i in (0..ca.len()).step_by(32) {
        let x = _mm256_loadu_si256(ca.as_ptr().add(i) as *const __m256i);
        let y = _mm256_loadu_si256(cb.as_ptr().add(i) as *const __m256i);
        let gap = _mm256_cmpgt_epi8(zero, _mm256_or_si256(x, y));
        let eq = _mm256_cmpeq_epi8(x, y);
        let mn = _mm256_and_si256(_mm256_min_epu8(x, y), nibble);
        let mx = _mm256_and_si256(_mm256_max_epu8(x, y), nibble);
        let idx = _mm256_add_epi8(_mm256_shuffle_epi8(tri, mn), mx);
        let hi = _mm256_and_si256(_mm256_srli_epi16(idx, 4), nibble);
        let lo = _mm256_and_si256(idx, nibble);
        let mut acc = zero;
        for (k, table) in tables.iter().enumerate() {
            let m = _mm256_cmpeq_epi8(hi, _mm256_set1_epi8(k as i8));
            acc = _mm256_or_si256(acc, _mm256_and_si256(m, _mm256_shuffle_epi8(*table, lo)));
        }
        let d = _mm256_and_si256(eq, _mm256_shuffle_epi8(diag, mn));
        acc = _mm256_or_si256(_mm256_andnot_si256(eq, acc), d);
        acc = _mm256_andnot_si256(gap, acc);
        sum = _mm256_add_epi64(sum, _mm256_sad_epu8(acc, zero));
        sites += 32 - (_mm256_movemask_epi8(gap) as u32).count_ones();
    }
    let mut out = [0u64; 4];
    _mm256_storeu_si256(out.as_mut_ptr() as *mut __m256i, sum);
    (out.iter().sum(), sites)
}
