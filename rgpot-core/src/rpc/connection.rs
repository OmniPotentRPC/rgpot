// MIT License
// Copyright 2023--present rgpot developers

//! The open connections of one [`RpcClient`](crate::rpc::client::RpcClient).
//!
//! Opening a connection and asking the server for its capabilities takes
//! several round trips, which is most of a call to a cheap potential. A
//! connection is therefore kept after a call that succeeded and serves later
//! calls.
//!
//! Each call takes a connection out of the [`Pool`] for its own use and
//! opens one when none is idle. Threads that share a client hence never
//! share a connection and never wait for each other in the client.
//!
//! A kept connection is dropped, and a new one opened, when the server has
//! closed it, as after a restart. A request is never sent twice: a server
//! that goes away while it works on a call fails that call, and the next
//! call connects again. A connection is also dropped after any failed call.

use std::future::Future;
use std::pin::{pin, Pin};
use std::sync::{Mutex, PoisonError};
use std::time::Duration;

use capnp_rpc::{rpc_twoparty_capnp, twoparty, RpcSystem};
use futures::future::{select, Either};
use futures::AsyncReadExt;
use tokio::runtime::Runtime;

use crate::compat::Expectation;
use crate::rpc::schema::potential;

/// How long a silent peer is trusted before the system probes it, and the
/// time between probes. A host that vanished without closing its end is
/// noticed this way, both between calls and while a call waits.
const KEEPALIVE_IDLE: Duration = Duration::from_secs(60);
const KEEPALIVE_INTERVAL: Duration = Duration::from_secs(10);

/// Why a call returned no answer.
pub(super) enum CallError {
    /// The server does not meet the expectation.
    Refused(String),
    /// The connection or the call failed.
    Failed(String),
}

impl From<CallError> for String {
    fn from(error: CallError) -> Self {
        match error {
            CallError::Refused(why) | CallError::Failed(why) => why,
        }
    }
}

/// Idle connections to one server.
pub(super) struct Pool {
    addr: String,
    idle: Mutex<Vec<Connection>>,
}

impl Pool {
    pub(super) fn new(addr: String) -> Self {
        Self {
            addr,
            idle: Mutex::new(Vec::new()),
        }
    }

    /// Run `work` on a connection to a server that meets `want`.
    pub(super) fn call<T, F, Fut>(&self, want: &Expectation, work: F) -> Result<T, CallError>
    where
        T: Send + 'static,
        F: FnOnce(potential::Client) -> Fut,
        Fut: Future<Output = Result<T, String>>,
    {
        let mut connection = self.take().map_err(CallError::Failed)?;
        let answer = connection.run(want, work)?;
        self.idle
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .push(connection);
        Ok(answer)
    }

    fn take(&self) -> Result<Connection, String> {
        loop {
            let kept = self
                .idle
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .pop();
            match kept {
                // The parent of a forked process still uses the socket and the
                // event queue. Dropping them here would disturb it.
                Some(connection) if connection.process != std::process::id() => {
                    std::mem::forget(connection);
                }
                Some(connection) if connection.is_open() => return Ok(connection),
                Some(_) => {}
                None => return Connection::open(&self.addr),
            }
        }
    }
}

/// One connection with the runtime that drives it.
///
/// The fields drop in this order, so the socket goes before its runtime.
struct Connection {
    server: potential::Client,
    system: Pin<Box<RpcSystem<rpc_twoparty_capnp::Side>>>,
    /// The same socket, to look for a closed peer between calls.
    socket: std::net::TcpStream,
    /// What the server has been found to meet.
    met: Vec<Expectation>,
    /// The process that opened the connection.
    process: u32,
    runtime: Runtime,
}

// SAFETY: only the reference counts and cells of `capnp_rpc` keep the
// compiler from deriving `Send`. Every one of them is reachable from
// `server` and `system` alone: `open` creates both, no task is spawned, and
// `run` is the one place that lends out a clone of `server`, to a future
// that is dropped before `run` returns and whose answer is `Send`. The whole
// graph hence moves between threads as one value, and `capnp_rpc` keeps no
// thread-local state. `Connection` is not `Sync`.
unsafe impl Send for Connection {}

impl Connection {
    fn open(addr: &str) -> Result<Self, String> {
        // The calling thread drives the socket itself. A worker thread would
        // add a wake-up to every reply.
        let runtime = tokio::runtime::Builder::new_current_thread()
            .enable_io()
            .build()
            .map_err(|e| format!("failed to create tokio runtime: {e}"))?;
        let (stream, socket) = runtime.block_on(async {
            let stream = tokio::net::TcpStream::connect(addr)
                .await
                .map_err(|e| format!("connection failed: {e}"))?;
            stream
                .set_nodelay(true)
                .map_err(|e| format!("set_nodelay failed: {e}"))?;
            let keepalive = socket2::TcpKeepalive::new()
                .with_time(KEEPALIVE_IDLE)
                .with_interval(KEEPALIVE_INTERVAL);
            socket2::SockRef::from(&stream)
                .set_tcp_keepalive(&keepalive)
                .map_err(|e| format!("set_tcp_keepalive failed: {e}"))?;
            let stream = stream
                .into_std()
                .map_err(|e| format!("connection failed: {e}"))?;
            let socket = stream
                .try_clone()
                .map_err(|e| format!("connection failed: {e}"))?;
            let stream = tokio::net::TcpStream::from_std(stream)
                .map_err(|e| format!("connection failed: {e}"))?;
            Ok::<_, String>((stream, socket))
        })?;

        let (reader, writer) = tokio_util::compat::TokioAsyncReadCompatExt::compat(stream).split();
        let network = twoparty::VatNetwork::new(
            futures::io::BufReader::new(reader),
            futures::io::BufWriter::new(writer),
            rpc_twoparty_capnp::Side::Client,
            Default::default(),
        );
        let mut system = RpcSystem::new(Box::new(network), None);
        let server = system.bootstrap(rpc_twoparty_capnp::Side::Server);
        Ok(Self {
            server,
            system: Box::pin(system),
            socket,
            met: Vec::new(),
            process: std::process::id(),
            runtime,
        })
    }

    /// Whether the connection can carry another call. A server that closed
    /// its end reads as end of file or as an error. Nothing is due between
    /// calls, so bytes that wait here announce the end of the connection.
    fn is_open(&self) -> bool {
        matches!(
            self.socket.peek(&mut [0]),
            Err(e) if e.kind() == std::io::ErrorKind::WouldBlock
        )
    }

    fn run<T, F, Fut>(&mut self, want: &Expectation, work: F) -> Result<T, CallError>
    where
        F: FnOnce(potential::Client) -> Fut,
        Fut: Future<Output = Result<T, String>>,
    {
        let Self {
            server,
            system,
            met,
            runtime,
            ..
        } = self;
        runtime.block_on(async {
            let call = pin!(async {
                if !met.iter().any(|known| known.covers(want)) {
                    crate::compat::check_server(server, want)
                        .await
                        .map_err(CallError::Refused)?;
                    met.push(want.clone());
                }
                work(server.clone()).await.map_err(CallError::Failed)
            });
            match select(call, system.as_mut()).await {
                Either::Left((answer, _)) => answer,
                // The connection ended. The call sees that as its own error.
                Either::Right((_, call)) => call.await,
            }
        })
    }
}
