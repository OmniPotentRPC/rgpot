// MIT License
// Copyright 2023--present rgpot developers

//! An `RpcClient` in a process that forks, as Python's `multiprocessing`
//! does. The child must not use the connection of its parent.
//!
//! The test has a program of its own: a child process keeps every socket of
//! the tests that run beside it.
#![cfg(unix)]

mod rpc_echo;

use rpc_echo::{call, Running};

#[test]
fn a_forked_process_opens_its_own_connection() {
    extern "C" {
        fn fork() -> i32;
        fn waitpid(pid: i32, status: *mut i32, options: i32) -> i32;
        fn _exit(code: i32) -> !;
    }
    let server = Running::start();
    let client = server.client();
    call(&client, 1.0).expect("before the fork");
    let child = unsafe { fork() };
    if child == 0 {
        let answered = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            (0..5).all(|i| call(&client, f64::from(i)).is_ok())
        }));
        unsafe { _exit(i32::from(!matches!(answered, Ok(true)))) };
    }
    assert!(child > 0, "fork failed");
    let mut status = 0;
    assert_eq!(unsafe { waitpid(child, &mut status, 0) }, child);
    assert_eq!(status, 0, "the child got no answer");
    for i in 0..5 {
        call(&client, f64::from(i)).expect("after the fork");
    }
    assert_eq!(server.counts.read(), (2, 2, 11));
}
