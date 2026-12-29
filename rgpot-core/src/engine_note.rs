// MIT License
// Copyright 2023--present rgpot developers

//! The lines that this process has shown of what engine libraries said.

use std::collections::BTreeSet;
use std::sync::{Mutex, PoisonError};

static SHOWN: Mutex<BTreeSet<String>> = Mutex::new(BTreeSet::new());

/// The text for standard error of `line`, which reads `<engine>: <message>`,
/// or `None` when this process has shown it before.
pub(crate) fn unseen(line: &str) -> Option<String> {
    SHOWN
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .insert(line.to_owned())
        .then(|| format!("rgpot: {line}"))
}
