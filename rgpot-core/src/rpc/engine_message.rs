// MIT License
// Copyright 2023--present rgpot developers

//! What engine libraries said with the results of the last calculation over
//! RPC, kept for the thread that asked, as the last error is.

use std::cell::RefCell;
use std::ffi::{CStr, CString};

use crate::Potentials_capnp::potential_result;

thread_local! {
    static LAST: RefCell<Vec<CString>> = const { RefCell::new(Vec::new()) };
}

/// Forget the messages of the calculation before this one.
pub(crate) fn begin() {
    LAST.with(|last| last.borrow_mut().clear());
}

/// The message of `result`. It is empty for a server that predates the field,
/// and one that cannot be read does not cost the caller the energy.
pub(crate) fn read(result: potential_result::Reader<'_>) -> String {
    result
        .get_engine_message()
        .map(|text| String::from_utf8_lossy(text.as_bytes()).into_owned())
        .unwrap_or_default()
}

/// Keep the messages of a finished calculation, one for each geometry, and
/// write each line to standard error the first time this process gets it.
pub(crate) fn keep(messages: impl IntoIterator<Item = String>) {
    let kept = messages.into_iter().map(|message| {
        for line in message.lines() {
            if let Some(text) = crate::engine_note::unseen(line) {
                eprintln!("{text}");
            }
        }
        CString::new(message.replace('\0', " ")).unwrap_or_default()
    });
    let kept = kept.collect();
    LAST.with(|last| *last.borrow_mut() = kept);
}

/// Pass the message of `geometry` to `read`, an empty one when there is none.
pub(crate) fn with<T>(geometry: usize, read: impl FnOnce(&CStr) -> T) -> T {
    LAST.with(|last| read(last.borrow().get(geometry).map_or(c"", CString::as_c_str)))
}

/// What an engine library said with a result of the last calculation that
/// this thread made through an [`RpcClient`](crate::rpc::client::RpcClient).
///
/// `geometry` counts the inputs of a batch from 0, and is 0 for a single
/// calculation. The text has one line `<engine>: <message>` for each message.
/// It is empty when the engine said nothing, when the server is too old to
/// tell, after a calculation that failed and for a `geometry` out of range.
pub fn engine_message(geometry: usize) -> String {
    with(geometry, |text| text.to_string_lossy().into_owned())
}
