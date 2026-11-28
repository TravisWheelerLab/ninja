//! The sixteen-class protein kernel on NEON (aarch64, which always has
//! it): the same sixteen-lane byte shuffle (`tbl`) as the SSSE3 kernel in
//! `protein_simd`, 16 sites per step. There is no gather on NEON, so the
//! exact kernel uses the portable loop here.
#![allow(unsafe_code)]

use super::protein::{ClassTable, TRI};
use std::arch::aarch64::*;

/// The sixteen-class kernel's result; NEON is part of aarch64, so it is
/// always available. The rows must be a multiple of 16 long.
#[inline]
pub(crate) fn classes(ca: &[u8], cb: &[u8], t: &ClassTable) -> Option<(u64, u32)> {
    // SAFETY: NEON is a baseline feature of aarch64.
    Some(unsafe { classes_neon(ca, cb, t) })
}

/// # Safety
/// NEON must be available, which on aarch64 it is.
#[target_feature(enable = "neon")]
unsafe fn classes_neon(ca: &[u8], cb: &[u8], t: &ClassTable) -> (u64, u32) {
    debug_assert_eq!(ca.len(), cb.len());
    debug_assert_eq!(ca.len() % 16, 0);
    let nibble = vdupq_n_u8(0x0F);
    let high = vdupq_n_u8(0x80);
    let tri = vld1q_u8(TRI.as_ptr());
    let mut tables = [vdupq_n_u8(0); 8];
    for (k, table) in tables.iter_mut().enumerate() {
        *table = vld1q_u8(t.off.as_ptr().add(16 * k));
    }
    let diag = vld1q_u8(t.diag.as_ptr());
    let mut total = 0u64;
    let mut sites = 0u32;
    for i in (0..ca.len()).step_by(16) {
        let x = vld1q_u8(ca.as_ptr().add(i));
        let y = vld1q_u8(cb.as_ptr().add(i));
        // 0xFF where either byte has its high bit set: a gap on either side
        let gap = vtstq_u8(vorrq_u8(x, y), high);
        let eq = vceqq_u8(x, y);
        let mn = vandq_u8(vminq_u8(x, y), nibble);
        let mx = vandq_u8(vmaxq_u8(x, y), nibble);
        let idx = vaddq_u8(vqtbl1q_u8(tri, mn), mx);
        let hi = vshrq_n_u8::<4>(idx);
        let lo = vandq_u8(idx, nibble);
        let mut acc = vdupq_n_u8(0);
        for (k, table) in tables.iter().enumerate() {
            let m = vceqq_u8(hi, vdupq_n_u8(k as u8));
            acc = vorrq_u8(acc, vandq_u8(m, vqtbl1q_u8(*table, lo)));
        }
        let d = vandq_u8(eq, vqtbl1q_u8(diag, mn));
        acc = vorrq_u8(vbicq_u8(acc, eq), d);
        acc = vbicq_u8(acc, gap);
        total += vaddlvq_u8(acc) as u64;
        sites += 16 - (vaddlvq_u8(vshrq_n_u8::<7>(gap)) as u32);
    }
    (total, sites)
}
