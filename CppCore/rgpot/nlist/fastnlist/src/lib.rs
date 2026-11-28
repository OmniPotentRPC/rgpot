//! Minimum-image vectors from minimage.
//!
//! The C entry points are what the Fortran water potential calls. A
//! failure is a negative code plus a thread-local message.

use std::cell::RefCell;
use std::ffi::CString;
use std::os::raw::c_char;

use minimage::{wrap_many, Cell};

/// Width given to an open axis in the axis wrap. A component folds only
/// once its magnitude reaches half this width.
const OPEN_AXIS_WRAP_WIDTH: f64 = 1.0e16;

thread_local! {
    static LAST_ERROR: RefCell<Option<CString>> = const { RefCell::new(None) };
}

fn clear_error() {
    LAST_ERROR.with(|slot| *slot.borrow_mut() = None);
}

fn fail(msg: &str) -> i32 {
    let text = msg.replace('\0', " ");
    let owned = CString::new(text).unwrap_or_else(|_| CString::new("fastnlist error").unwrap());
    LAST_ERROR.with(|slot| *slot.borrow_mut() = Some(owned));
    -1
}

/// Thread-local message for the most recent negative return.
///
/// # Safety
///
/// The pointer is valid until the next fastnlist call on this thread.
#[no_mangle]
pub unsafe extern "C" fn rgpot_fast_last_error() -> *const c_char {
    LAST_ERROR.with(|slot| match slot.borrow().as_ref() {
        Some(msg) => msg.as_ptr(),
        None => std::ptr::null(),
    })
}

fn triples<'a>(ptr: *const f64, n: usize) -> Result<&'a [[f64; 3]], i32> {
    if n == 0 {
        return Ok(&[]);
    }
    if ptr.is_null() {
        return Err(fail("null coordinate buffer"));
    }
    Ok(unsafe { std::slice::from_raw_parts(ptr as *const [f64; 3], n) })
}

fn cell_rows(cell9: *const f64) -> Result<[[f64; 3]; 3], i32> {
    if cell9.is_null() {
        return Err(fail("null cell"));
    }
    let s = unsafe { std::slice::from_raw_parts(cell9, 9) };
    Ok([[s[0], s[1], s[2]], [s[3], s[4], s[5]], [s[6], s[7], s[8]]])
}

fn periodic3(periodic: *const i32) -> Result<[bool; 3], i32> {
    if periodic.is_null() {
        return Err(fail("null periodic flags"));
    }
    let s = unsafe { std::slice::from_raw_parts(periodic, 3) };
    Ok([s[0] != 0, s[1] != 0, s[2] != 0])
}

/// False for zero, negatives and NaN.
fn positive(x: f64) -> bool {
    x > 0.0
}

fn orthorhombic(cell: &[[f64; 3]; 3]) -> bool {
    cell[0][1] == 0.0
        && cell[0][2] == 0.0
        && cell[1][0] == 0.0
        && cell[1][2] == 0.0
        && cell[2][0] == 0.0
        && cell[2][1] == 0.0
}

fn wrap_into(cell: &Cell, diffs: &[[f64; 3]], out: &mut [[f64; 3]]) -> Result<(), i32> {
    wrap_many(cell, diffs, out).map_err(|err| fail(&err.to_string()))
}

/// Full-cell minimum-image wrap. See `fastnlist.h`.
///
/// # Safety
///
/// `cell9` is 9 doubles. `diffs` and `out` are `n * 3` doubles.
#[no_mangle]
pub unsafe extern "C" fn rgpot_fast_wrap(
    cell9: *const f64,
    diffs: *const f64,
    n: usize,
    out: *mut f64,
) -> i32 {
    let cell = match cell_rows(cell9) {
        Ok(v) => v,
        Err(code) => return code,
    };
    let diffs = match triples(diffs, n) {
        Ok(v) => v,
        Err(code) => return code,
    };
    if n > 0 && out.is_null() {
        return fail("null wrap output");
    }
    let sim = match Cell::from_vesin(cell) {
        Ok(c) => c,
        Err(err) => return fail(&err.to_string()),
    };
    let out = if n == 0 {
        &mut [][..]
    } else {
        unsafe { std::slice::from_raw_parts_mut(out as *mut [f64; 3], n) }
    };
    match wrap_into(&sim, diffs, out) {
        Ok(()) => {
            clear_error();
            0
        }
        Err(code) => code,
    }
}

/// Orthorhombic wrap that skips open axes. See `fastnlist.h`.
///
/// # Safety
///
/// `cell9` is 9 doubles. `periodic` is 3 ints. `diffs` and `out` are
/// `n * 3` doubles.
#[no_mangle]
pub unsafe extern "C" fn rgpot_fast_wrap_axes(
    cell9: *const f64,
    periodic: *const i32,
    diffs: *const f64,
    n: usize,
    out: *mut f64,
) -> i32 {
    let cell = match cell_rows(cell9) {
        Ok(v) => v,
        Err(code) => return code,
    };
    let periodic = match periodic3(periodic) {
        Ok(v) => v,
        Err(code) => return code,
    };
    let diffs = match triples(diffs, n) {
        Ok(v) => v,
        Err(code) => return code,
    };
    if n > 0 && out.is_null() {
        return fail("null wrap output");
    }
    if !orthorhombic(&cell) {
        return fail("axis wrap requires an orthorhombic cell");
    }
    // An open axis gets a width no difference in this library can cross,
    // so the orthorhombic wrap leaves that component alone.
    let mut widths = [cell[0][0], cell[1][1], cell[2][2]];
    for k in 0..3 {
        if periodic[k] {
            if !positive(widths[k]) {
                return fail("periodic axis has a non-positive width");
            }
        } else {
            widths[k] = OPEN_AXIS_WRAP_WIDTH;
        }
    }
    let sim = match Cell::ortho(widths[0], widths[1], widths[2]) {
        Ok(c) => c,
        Err(err) => return fail(&err.to_string()),
    };
    let out = if n == 0 {
        &mut [][..]
    } else {
        unsafe { std::slice::from_raw_parts_mut(out as *mut [f64; 3], n) }
    };
    match wrap_into(&sim, diffs, out) {
        Ok(()) => {
            clear_error();
            0
        }
        Err(code) => code,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn round_away(t: f64) -> f64 {
        (t + 0.5_f64.copysign(t)) as i64 as f64
    }

    #[test]
    fn wrap_matches_round_away_off_the_tie() {
        let cell = [[10.0, 0.0, 0.0], [0.0, 12.0, 0.0], [0.0, 0.0, 14.0]];
        let diffs = [[9.2, -0.4, 3.0], [-6.0, 7.0, -8.0], [0.0, 0.0, 0.0]];
        let mut out = [[0.0; 3]; 3];
        let sim = Cell::from_vesin(cell).unwrap();
        wrap_many(&sim, &diffs, &mut out).unwrap();
        for (d, w) in diffs.iter().zip(out.iter()) {
            let widths = [10.0, 12.0, 14.0];
            for k in 0..3 {
                let folded = d[k] - widths[k] * round_away(d[k] / widths[k]);
                assert!((w[k] - folded).abs() < 1e-12, "{} vs {}", w[k], folded);
            }
        }
    }

    #[test]
    fn axis_wrap_leaves_an_open_axis_and_clears_an_earlier_error() {
        let cell = [10.0, 0.0, 0.0, 0.0, 12.0, 0.0, 0.0, 0.0, 14.0];
        let skewed = [10.0, 0.0, 0.0, 1.0, 12.0, 0.0, 0.0, 0.0, 14.0];
        let periodic = [1, 1, 0];
        let diffs = [9.0, -7.0, 20.0];
        let mut out = [0.0; 3];
        let rc = unsafe {
            rgpot_fast_wrap_axes(
                skewed.as_ptr(),
                periodic.as_ptr(),
                diffs.as_ptr(),
                1,
                out.as_mut_ptr(),
            )
        };
        assert!(rc < 0);
        assert!(!unsafe { rgpot_fast_last_error() }.is_null());
        let rc = unsafe {
            rgpot_fast_wrap_axes(
                cell.as_ptr(),
                periodic.as_ptr(),
                diffs.as_ptr(),
                1,
                out.as_mut_ptr(),
            )
        };
        assert_eq!(rc, 0);
        assert_eq!(out, [-1.0, 5.0, 20.0]);
        assert!(unsafe { rgpot_fast_last_error() }.is_null());
    }
}
