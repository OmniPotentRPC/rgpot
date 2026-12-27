"""ASE calculator backed by an rgpot Cap'n Proto potential server.

The connection belongs to this calculator (F3). A second thread that
enters :meth:`calculate` or :meth:`close` while the first is inside
raises ``RuntimeError``.

Units follow the Cap'n Proto ``ForceInput`` defaults (Angstrom / eV),
which are ASE's units.

A server whose energy is a statistical estimate (``Capabilities``
``energyStochastic``, for example QMCPACK) returns no forces. The calculator
then implements ``energy`` and ``free_energy`` only, and each result carries
``energy_uncertainty`` (one standard error, eV) and ``energy_samples`` (the
effective independent samples behind it) in ``results``.

A server that evaluates a fitted model (the ``GPR`` backend) samples nothing
and returns forces. ``energy_uncertainty`` is then the standard deviation of
the energy that the model predicts, and ``energy_samples`` is zero.

What an engine library says with a successful result, for example that it may
belong to a higher state than the ground state, is ``engine_message`` in
``results``: one line ``<engine>: <message>`` for each message. The first time
that a process gets a line it also goes to standard error, unless
:meth:`~RgpotRpcCalculator.spawn` started the server, which writes there itself.
An older server sends none.

``Capabilities.periodic`` says whether the potential applies periodic
boundaries. ``unsupported`` means that it evaluates the atoms as an open
molecule, and a structure that ``pbc`` repeats along any axis raises
``CalculatorError``. ``unknown`` (what the client reads when a server predates
the field or leaves it unset) refuses nothing.

``Capabilities.openAxes`` says what the server does with an axis that ASE's
``pbc`` leaves open. The calculator sends a full cell unchanged and names the
open axes beside it. A server that cannot follow them raises
``CalculatorError``. An older server does not say, and the calculator warns
once that it may count images across them.

The calculator asks for the capabilities when it connects and keeps the answer.
Another client can configure the server again behind the connection, so it asks
once more where the kept answer would decide something the reply cannot
contradict: before a stress, before it refuses forces or a periodic structure,
when a reply does not
fit the answer (forces from an energy-only server or none from another, a
stress nobody asked for), and after a call that failed.
"""

from __future__ import annotations

import atexit
import asyncio
import os
import socket
import subprocess
import sys
import threading
import warnings
import weakref
from collections import deque
from collections.abc import Awaitable, Callable, Iterable
from pathlib import Path
from typing import Any

import numpy as np
from ase.calculators.calculator import (
    Calculator,
    CalculatorError,
    PropertyNotImplementedError,
    all_changes,
)

from rgpot._schema import load_potentials_schema, schema_path
from rgpot.ase._registry import register_calculator as _register_calculator
from rgpot.ase.calculator import _kernel_box, _voigt
from rgpot.ase.claim import ConnectionClaim

PROTOCOL_FAMILY = "rgpot.potentials"
PROTOCOL_MAJOR = 1
PROTOCOL_MINOR = 2
# The minor that introduced the orbital-key fields. It is a fixed number so a
# later PROTOCOL_MINOR bump does not raise the floor for keyed requests.
ORBITAL_KEY_INTRODUCED_MINOR = 2
# A server does not state its cutoff. Images in a box that the client makes
# stay twice this far apart, which leaves the 100 Angstrom cube of a structure
# narrower than 50 Angstrom as it is.
_OPEN_REACH_ANGSTROM = 25.0


# Cap'n Proto element codes of List(Int32) and List(Float64).
_INT32_ELEMENTS = 4
_FLOAT64_ELEMENTS = 5
# Words a PotentialResult takes beside its list, with room for new fields.
_RESULT_HEAD_WORDS = 256
# The requests of a batch that wait for their reply are limited in number and
# in bytes, so that the server never holds a long batch at once.
_MAX_IN_FLIGHT = 64
_MAX_BYTES_IN_FLIGHT = 8 << 20


def _list_pointer(at: int, target: int, code: int, count: int) -> int:
    """Cap'n Proto pointer in word ``at`` to a list that starts at ``target``."""
    return (count << 35) | (code << 32) | ((target - at - 1) << 2) | 1


def _force_input(schema: Any, positions: Any, numbers: Any, box: Any) -> Any:
    """``ForceInput`` reader over one buffer that holds the three arrays.

    pycapnp sets a list one Python object at a time. The arrays are copied
    into a message segment instead: word 0 points to the root struct, which has
    no data words (every scalar field keeps its default) and three pointers,
    ``pos``, ``atmnrs`` and ``box`` (ordinals 0 to 2).
    """
    pos = np.asarray(positions, dtype="<f8").ravel()
    num = np.asarray(numbers, dtype="<i4").ravel()
    cell = np.asarray(box, dtype="<f8").ravel()[:9]
    cell_at = 4
    pos_at = cell_at + cell.size
    num_at = pos_at + pos.size
    words = np.zeros(num_at + (num.size + 1) // 2, dtype="<u8")
    words[:cell_at] = (
        3 << 48,
        _list_pointer(1, pos_at, _FLOAT64_ELEMENTS, pos.size),
        _list_pointer(2, num_at, _INT32_ELEMENTS, num.size),
        _list_pointer(3, cell_at, _FLOAT64_ELEMENTS, cell.size),
    )
    doubles = words.view("<f8")
    doubles[cell_at:pos_at] = cell
    doubles[pos_at:num_at] = pos
    words.view("<i4")[2 * num_at : 2 * num_at + num.size] = num
    return schema.ForceInput.from_segments([words])


def _force_array(schema: Any, forces: Any) -> np.ndarray:
    """The ``forces`` list of a reply as an (N, 3) array.

    pycapnp reads a list one Python object at a time. The list is copied into
    a message of its own instead, where it is the last thing allocated and so
    the tail of the segment.
    """
    count = len(forces)
    holder = schema.PotentialResult.new_message(count + _RESULT_HEAD_WORDS)
    holder.forces = forces
    segments = holder.to_segments()
    if len(segments) != 1:
        return np.array(forces, dtype=float).reshape(-1, 3)
    tail = len(segments[0]) - 8 * count
    return np.frombuffer(segments[0], "<f8", count, tail).astype(float).reshape(-1, 3)


class ProtocolMinorMismatchError(RuntimeError):
    """The server advertises a protocol minor below what a request needs.

    ``required_minor`` is the minor the request needs, ``server_minor`` the
    one the server advertised and ``client_minor`` the one this client
    implements. ``feature`` names the request field that set the floor.
    """

    def __init__(
        self,
        feature: str,
        required_minor: int,
        server_minor: int,
        client_minor: int,
    ) -> None:
        self.feature = feature
        self.required_minor = int(required_minor)
        self.server_minor = int(server_minor)
        self.client_minor = int(client_minor)
        super().__init__(
            f"ForceInput {feature} requires RPC protocol minor "
            f"{self.required_minor}, but the server advertises "
            f"{self.server_minor} (the client implements "
            f"{self.client_minor})"
        )


def _capnp() -> Any:
    """Import capnp on first use so the module imports without the package."""
    import capnp  # pyright: ignore[reportMissingImports]

    return capnp


def _schema_path() -> Path:
    return schema_path()


_NO_PERIODIC_BOUNDARIES = (
    "RgpotRpcCalculator: the potential of the connected server has no periodic "
    "boundaries, and would give the energy of the open molecule; set pbc=False "
    "for a molecule, or start potserv with a potential that has them, such as "
    "LJ in place of LJCluster or TBLiteGFN2 in place of XTB"
)


_NO_FORCES = (
    "RgpotRpcCalculator: the connected server potential "
    "returns an energy with an error bar and no forces"
)


_NO_OPEN_AXES = (
    "RgpotRpcCalculator: the connected server repeats a structure along every "
    "cell vector, and pbc leaves one open; drop the cell of an isolated "
    "structure, or set pbc along every vector"
)
_OPEN_AXES_UNKNOWN = (
    "RgpotRpcCalculator: the connected server does not say whether it follows "
    "pbc, and may count images across an open axis of this cell"
)


_shown_messages: set[str] = set()
_shown_lock = threading.Lock()


def _show_engine_message(message: str) -> None:
    """Write each line of an engine's message once in this process."""
    with _shown_lock:
        for line in message.split("\n"):
            if line not in _shown_messages:
                _shown_messages.add(line)
                print(f"rgpot: {line}", file=sys.stderr, flush=True)


def _fully_periodic_cell(atoms: Any) -> bool:
    """True for a rank-3 cell with every periodic flag set."""
    if atoms is None:
        return False
    cell = getattr(atoms, "cell", None)
    if cell is None or not hasattr(cell, "rank"):
        return False
    pbc = np.asarray(getattr(atoms, "pbc", False), dtype=bool)
    return cell.rank == 3 and pbc.size > 0 and bool(np.all(pbc))


def _request_box(atoms: Any) -> np.ndarray:
    """Cell sent to the server, row-major, in Angstrom.

    A full cell is the caller's, whatever the periodic flags, because an
    electronic structure server uses it as its simulation box. Otherwise each
    axis without a lattice vector is open, and gets a length that keeps the
    images of the structure away from it.
    """
    cell = np.asarray(atoms.cell.array, dtype=np.float64)
    if atoms.cell.rank == 3:
        return cell
    repeats = np.asarray(atoms.pbc, dtype=bool) & cell.any(axis=1)
    return _kernel_box(atoms.positions, cell, repeats, _OPEN_REACH_ANGSTROM)


def _open_in_full_cell(atoms: Any) -> bool:
    """True for a full cell that the structure does not repeat along."""
    return atoms.cell.rank == 3 and not bool(np.all(atoms.pbc))


def _periodic_support(capabilities: Any) -> bool | None:
    """Whether the potential applies periodic boundaries.

    True means it does, False means it does not, and None means the server
    did not say. A reply object from before ``Capabilities.periodic`` has no
    such attribute, and when a server predates the field or leaves it unset
    the client reads ``unknown``. Both map to None, so the client keeps the
    stress behaviour it had before the field existed.
    """
    value = getattr(capabilities, "periodic", None)
    if value is None:
        return None
    raw = getattr(value, "raw", None)
    if isinstance(raw, int) and not isinstance(raw, bool):
        if raw == 0:
            return None
        if raw == 1:
            return False
        if raw == 2:
            return True
    name = str(getattr(value, "name", value)).rsplit(".", 1)[-1].lower()
    if name in {"unknown", "none", "", "0"}:
        return None
    if name in {"supported", "yes", "true", "2"}:
        return True
    if name in {"unsupported", "no", "false", "1"}:
        return False
    return None


def _open_axis_support(capabilities: Any) -> str:
    """``Capabilities.openAxes`` as text, ``unknown`` from an older server."""
    value = getattr(capabilities, "openAxes", "unknown")
    return str(getattr(value, "name", value)).rsplit(".", 1)[-1]


def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("localhost", 0))
        return int(sock.getsockname()[1])


class RgpotRpcCalculator(Calculator):
    """ASE calculator that evaluates a potential through potserv.

    Parameters
    ----------
    host, port:
        Address of a running potserv instance.
    server_proc:
        Optional managed process this calculator stops on :meth:`close`.
        Prefer :meth:`spawn`.
    orbital_key:
        Optional image or bead key. ``atoms.info["rgpot_orbital_key"]``
        overrides it for one calculation.

    Attributes
    ----------
    energy_stochastic:
        True when the server declares its energy a statistical estimate.
    """

    implemented_properties = [  # noqa: RUF012
        "energy",
        "free_energy",
        "forces",
    ]
    # The connection is a session (F3), not the pure protocol.
    reentrant = False
    # Whether the kept capabilities are those of this connection.
    _capabilities_known = False
    # Set while get_property("stress"), which has just asked, calculates.
    _stress_checked = False
    _server_has_forces = True
    _server_open_axes = "unknown"
    _server_periodic: bool | None = None
    _open_axes_warned = False
    _server_has_hvp = False
    _server_proc: subprocess.Popen[bytes] | None = None

    def __init__(
        self,
        host: str = "localhost",
        port: int = 12345,
        *,
        server_proc: subprocess.Popen[bytes] | None = None,
        orbital_key: int | None = None,
        **kwargs: Any,
    ) -> None:
        super().__init__(**kwargs)
        self._host = host
        self._port = int(port)
        self._server_proc = server_proc
        self._orbital_key = None if orbital_key is None else int(orbital_key)
        self._server_protocol_minor: int | None = None
        self._claim = ConnectionClaim("RgpotRpcCalculator")

        self._schema = load_potentials_schema()
        self._loop = asyncio.new_event_loop()
        asyncio.set_event_loop(self._loop)
        self._kj = _capnp().kj_loop()
        self._closed = False
        self._pot: Any = None
        self._client: Any = None
        self._connection: Any = None
        self._exit_hook: Any = None
        self._server_has_stress = False
        self._server_has_forces = True
        self._server_energy_stochastic = False
        self._server_periodic = None
        self._loop.run_until_complete(self._kj.__aenter__())
        try:
            self._loop.run_until_complete(self._connect())
        except BaseException:
            self.close()
            raise
        # Interpreter exit must run close() while this object is still
        # intact. The hook holds a weak reference so a dropped calculator
        # can still be collected and shut down from __del__.
        self._register_exit_hook()

    @staticmethod
    def _stop_server_proc(proc: subprocess.Popen[bytes]) -> None:
        try:
            proc.kill()
            proc.wait()
        finally:
            for pipe in (proc.stdin, proc.stdout, proc.stderr):
                if pipe is not None:
                    pipe.close()

    @classmethod
    def spawn(
        cls,
        server_bin: str | None,
        potential: str = "CuH2",
        port: int | None = None,
        *,
        startup_timeout: float = 30.0,
        **kwargs: Any,
    ) -> RgpotRpcCalculator:
        """Launch a managed potserv and return a calculator bound to it."""
        del startup_timeout
        if server_bin is None:
            server_bin = os.environ.get("RGPOT_POTSERV_BIN")
        if not server_bin or not Path(server_bin).exists():
            raise FileNotFoundError(
                f"potserv binary not found: {server_bin!r} "
                "(set the path or RGPOT_POTSERV_BIN)"
            )
        chosen = port or _free_port()
        proc: subprocess.Popen[bytes] = subprocess.Popen(
            [str(server_bin), str(chosen), potential],
            stdin=subprocess.DEVNULL,
            stdout=subprocess.DEVNULL,
        )
        try:
            return cls(host="localhost", port=chosen, server_proc=proc, **kwargs)
        except BaseException:
            cls._stop_server_proc(proc)
            raise

    def _register_exit_hook(self) -> None:
        ref = weakref.ref(self)

        def hook() -> None:
            calc = ref()
            if calc is None:
                return
            try:
                calc.close()
            except BaseException:
                return

        self._exit_hook = hook
        atexit.register(hook)

    def _unregister_exit_hook(self) -> None:
        hook = getattr(self, "_exit_hook", None)
        if hook is None:
            return
        atexit.unregister(hook)
        self._exit_hook = None

    def _drop_rpc_clients(self) -> None:
        """Drop capability clients while the KJ loop object still exists."""
        self._pot = None
        if hasattr(self, "_client"):
            self._client = None
        if hasattr(self, "_connection"):
            self._connection = None

    def close(self) -> None:
        """Disconnect and stop a managed server, if any."""
        if not hasattr(self, "_claim") or not hasattr(self, "_closed"):
            self._unregister_exit_hook()
            return
        with self._claim:
            try:
                if not self._closed:
                    self._closed = True
                    # Drop Python-side capability references before kj teardown.
                    # A client destroyed after the KJ loop aborts the process.
                    self._drop_rpc_clients()
                    if not self._loop.is_closed():
                        exit_coro: Any = None
                        try:
                            exit_coro = self._kj.__aexit__(None, None, None)
                            self._loop.run_until_complete(exit_coro)
                        except Exception:  # noqa: BLE001
                            # If teardown fails after creating the coroutine
                            # (for example because the loop closes), close the
                            # coroutine to avoid "never awaited" warnings.
                            if exit_coro is not None:
                                exit_coro.close()
                        except BaseException:
                            if exit_coro is not None:
                                exit_coro.close()
                            raise
                        finally:
                            if not self._loop.is_closed():
                                self._loop.close()
            finally:
                proc = self._server_proc
                if proc is not None:
                    self._server_proc = None
                    self._stop_server_proc(proc)
        self._unregister_exit_hook()

    def __del__(self) -> None:
        # Collection can run after the asyncio loop's finalizer has closed
        # that loop and before the KJ loop object is cleared. Drop clients
        # first, then use the same shutdown as an explicit close().
        try:
            self._drop_rpc_clients()
        except Exception:  # noqa: BLE001
            pass
        try:
            self.close()
        except BaseException:
            return

    def __enter__(self) -> "RgpotRpcCalculator":
        return self

    def __exit__(self, *exc: object) -> None:
        if exc and exc[0] is not None:
            try:
                self.close()
            except BaseException:  # noqa: BLE001, S110
                pass
        else:
            self.close()

    async def _connect(self) -> None:
        last_err: OSError | None = None
        for _ in range(120):
            try:
                connection = await _capnp().AsyncIoStream.create_connection(
                    host=self._host, port=self._port
                )
                client = _capnp().TwoPartyClient(connection)
                self._connection = connection
                self._client = client
                self._pot = client.bootstrap().cast_as(self._schema.Potential)
                await self._refresh_capabilities_async()
                return
            except OSError as exc:
                last_err = exc
                await asyncio.sleep(0.25)
        raise RuntimeError(
            "RgpotRpcCalculator: could not connect to "
            f"{self._host}:{self._port}: {last_err}"
        )

    async def _refresh_capabilities_async(self) -> None:
        try:
            reply = await self._pot.getCapabilities()
        except Exception as exc:  # noqa: BLE001
            raise RuntimeError(
                "RgpotRpcCalculator: getCapabilities RPC failed"
            ) from exc
        operations = {
            str(getattr(operation, "name", operation)).rsplit(".", 1)[-1].lower()
            for operation in reply.capabilities.operations
        }
        self._server_has_stress = "stress" in operations
        self._server_has_hvp = "hessianvector" in operations
        # A server that predates energyStochastic has no such field and
        # always returns forces.
        self._server_energy_stochastic = bool(
            getattr(reply.capabilities, "energyStochastic", False)
        )
        self._server_periodic = _periodic_support(reply.capabilities)
        self._server_open_axes = _open_axis_support(reply.capabilities)
        self._server_has_forces = (
            "forces" in operations or not self._server_energy_stochastic
        )
        properties = ["energy", "free_energy"]
        if self._server_has_forces:
            properties.append("forces")
        if self._server_has_stress:
            properties.append("stress")
        self.implemented_properties = properties
        self._capabilities_known = True

    def _ask_capabilities(self) -> None:
        try:
            self._loop.run_until_complete(self._refresh_capabilities_async())
        except Exception as exc:  # noqa: BLE001
            raise RuntimeError("RgpotRpcCalculator: RPC preflight failed") from exc

    def _asks_first(self, atoms: Any) -> bool:
        """True when the kept capabilities would decide what becomes of a
        structure. configure() can put another potential behind the
        connection."""
        return _open_in_full_cell(atoms) or (
            self._server_periodic is False and bool(np.any(atoms.pbc))
        )

    def _refuse_periodic(self, atoms: Any) -> None:
        if self._server_periodic is False and bool(np.any(atoms.pbc)):
            raise CalculatorError(_NO_PERIODIC_BOUNDARIES)

    def _periodic_flags(self, atoms: Any) -> list[bool] | None:
        """``ForceInput.periodic`` of a structure, or None to send no flags."""
        self._refuse_periodic(atoms)
        if not _open_in_full_cell(atoms):
            return None
        support = self._server_open_axes
        if support in {"supported", "simulationBox"}:
            return [bool(flag) for flag in atoms.pbc]
        if support == "unsupported":
            raise CalculatorError(_NO_OPEN_AXES)
        if not self._open_axes_warned:
            self._open_axes_warned = True
            warnings.warn(_OPEN_AXES_UNKNOWN, UserWarning, stacklevel=2)
        return None

    def _batch_flags(self, frames: list[Any]) -> list[list[bool] | None]:
        """:meth:`_periodic_flags` of each frame, before any is sent."""
        flags = []
        for index, frame in enumerate(frames):
            try:
                flags.append(self._periodic_flags(frame))
            except CalculatorError as exc:
                raise CalculatorError(f"{exc} (geometry {index})") from None
        return flags

    async def _request(
        self,
        positions: Any,
        numbers: Any,
        box: Any,
        orbital_key: int | None,
        periodic: list[bool] | None,
    ) -> Any:
        """``ForceInput`` of one frame, with an orbital key and flags if any."""
        if orbital_key is not None:
            await self._check_server_protocol(
                ORBITAL_KEY_INTRODUCED_MINOR, "orbital key"
            )
        fip = _force_input(self._schema, positions, numbers, box)
        if orbital_key is not None or periodic is not None:
            fip = fip.as_builder()
        if orbital_key is not None:
            fip.hasOrbitalKey = True
            fip.orbitalKey = int(orbital_key)
        if periodic is not None:
            fip.periodic = periodic
        return fip

    async def _calculate_async(
        self,
        positions: Any,
        numbers: Any,
        box: Any,
        orbital_key: int | None = None,
        *,
        periodic: list[bool] | None = None,
        request_stress: bool = False,
        accept_stress: bool = False,
    ) -> dict[str, Any]:
        fip = await self._request(positions, numbers, box, orbital_key, periodic)
        try:
            reply = (
                await self._pot.calculateStress(fip)
                if request_stress
                else await self._pot.calculate(fip)
            )
        except Exception as exc:  # noqa: BLE001
            raise RuntimeError("RgpotRpcCalculator: calculate RPC failed") from exc
        return self._evaluated(
            reply.result, request_stress=request_stress, accept_stress=accept_stress
        )

    def _evaluated(
        self, result: Any, *, request_stress: bool = False, accept_stress: bool = False
    ) -> dict[str, Any]:
        """ASE results of one ``PotentialResult``."""
        energy = float(result.energy)
        evaluated: dict[str, Any] = {
            "energy": energy,
            "free_energy": energy,
        }
        # A result written by an older server has none of these three fields:
        # its forces are valid and its energy carries no error bar.
        forces_valid = bool(getattr(result, "forcesValid", True))
        uncertainty = float(getattr(result, "energyUncertainty", 0.0))
        samples = int(getattr(result, "energySamples", 0))
        if forces_valid:
            evaluated["forces"] = _force_array(self._schema, result.forces)
        if not forces_valid or uncertainty != 0.0 or samples != 0:
            evaluated["energy_uncertainty"] = uncertainty
            evaluated["energy_samples"] = samples
        message = str(getattr(result, "engineMessage", ""))
        if message:
            evaluated["engine_message"] = message
            if self._server_proc is None:
                _show_engine_message(message)
        if accept_stress:
            tensor = np.asarray(result.stress, dtype=float)
            if tensor.size != 9:
                if request_stress:
                    raise PropertyNotImplementedError(
                        "RgpotRpcCalculator: the connected server potential "
                        "returned no stress"
                    )
            else:
                evaluated["stress"] = _voigt(tensor)
        return evaluated

    async def _batch_async(
        self,
        frames: list[Any],
        flags: list[list[bool] | None],
        send: Callable[[int, Any], Awaitable[Any]],
        read: Callable[[int, Any], Any],
    ) -> list[Any]:
        """Send a request for each frame without waiting for the replies before
        it, and return what ``read`` makes of each reply, in order."""
        waiting: deque[tuple[Any, int]] = deque()
        answers: list[Any] = []
        in_flight = 0
        sent = 0
        for index in range(len(frames)):
            if len(waiting) <= _MAX_IN_FLIGHT // 2:
                while sent < len(frames) and len(waiting) < _MAX_IN_FLIGHT:
                    frame = frames[sent]
                    size = 52 * len(frame)
                    if waiting and in_flight + size > _MAX_BYTES_IN_FLIGHT:
                        break
                    fip = await self._request(
                        frame.positions,
                        frame.numbers,
                        _request_box(frame),
                        frame.info.get("rgpot_orbital_key", self._orbital_key),
                        flags[sent],
                    )
                    waiting.append((send(sent, fip), size))
                    in_flight += size
                    sent += 1
            promise, size = waiting.popleft()
            in_flight -= size
            try:
                answers.append(read(index, await promise))
            except Exception as exc:  # noqa: BLE001
                # The text of a pycapnp exception ends with stack addresses.
                why = getattr(exc, "description", None) or exc
                raise RuntimeError(
                    f"RgpotRpcCalculator: geometry {index}: {why}"
                ) from exc
        return answers

    def _run_batch(
        self,
        frames: list[Any],
        flags: list[list[bool] | None],
        send: Callable[[int, Any], Awaitable[Any]],
        read: Callable[[int, Any], Any],
    ) -> list[Any]:
        try:
            return self._loop.run_until_complete(
                self._batch_async(frames, flags, send, read)
            )
        except ProtocolMinorMismatchError:
            raise
        except Exception:
            self._capabilities_known = False
            raise

    def calculate_many(self, frames: Iterable[Any]) -> list[dict[str, Any]]:
        """Energy and forces of many frames in one call.

        The requests go to the server without waiting for the replies before
        them, so many cheap frames pay for one round trip. Any server that
        serves single calculations serves a batch.

        Parameters
        ----------
        frames:
            ``ase.Atoms`` objects, which may differ in size.
            ``atoms.info["rgpot_orbital_key"]`` counts for each of them.

        Returns
        -------
        list of dict
            For each frame the ``energy``, ``free_energy`` and ``forces`` that
            :meth:`calculate` puts into ``results``, without ``forces`` and with
            ``energy_uncertainty`` and ``energy_samples`` from a server whose
            energy is an estimate. A frame whose engine said something has an
            ``engine_message``. ``results`` and ``atoms`` of the calculator
            keep their values.

        Raises
        ------
        CalculatorError
            When the server cannot leave an axis open that a frame does, or
            a frame is periodic and the potential has no periodic boundaries.
        RuntimeError
            When a request fails. The message names the first frame that
            failed, counted from 0.
        """
        batch = list(frames)
        with self._claim:
            if not batch:
                return []
            asks = any(self._asks_first(frame) for frame in batch)
            if asks or not self._capabilities_known:
                self._ask_capabilities()
            answers = self._run_batch(
                batch,
                self._batch_flags(batch),
                lambda _, fip: self._pot.calculate(fip),
                lambda _, reply: self._evaluated(reply.result),
            )
            if any(("forces" in one) != self._server_has_forces for one in answers):
                self._ask_capabilities()
            return answers

    def calculate_hvp_many(
        self, frames: Iterable[Any], directions: Iterable[Any]
    ) -> list[np.ndarray]:
        """Analytic Hessian-vector products of many frames in one call.

        Parameters
        ----------
        frames:
            ``ase.Atoms`` objects as for :meth:`calculate_many`. Repeat a
            frame to apply several directions to it.
        directions:
            One (N, 3) array for each frame, the displacement direction of
            each atom. It need not be normalised.

        Returns
        -------
        list of numpy.ndarray
            The second derivative of the energy times the direction, (N, 3)
            for each frame, in eV/Angstrom^2 times the unit of the direction.

        Raises
        ------
        PropertyNotImplementedError
            When the potential of the server has no analytic product.
        ValueError
            When the directions do not fit the frames.
        CalculatorError, RuntimeError
            As for :meth:`calculate_many`.
        """
        batch = list(frames)
        vectors = [np.asarray(one, dtype=np.float64) for one in directions]
        if len(vectors) != len(batch):
            raise ValueError(
                f"RgpotRpcCalculator: {len(batch)} frames and "
                f"{len(vectors)} directions"
            )
        for index, (frame, vector) in enumerate(zip(batch, vectors, strict=True)):
            if vector.shape != (len(frame), 3):
                raise ValueError(
                    f"RgpotRpcCalculator: geometry {index}: the direction has shape "
                    f"{vector.shape} and not {(len(frame), 3)}"
                )

        def send(index: int, fip: Any) -> Awaitable[Any]:
            # A list that is already in a message is copied as a whole.
            holder = _force_input(self._schema, vectors[index], (), ())
            return self._pot.calculateHvp(fip=fip, direction=holder.pos)

        def read(index: int, reply: Any) -> np.ndarray:
            product = _force_array(self._schema, reply.product)
            if product.shape != vectors[index].shape:
                raise RuntimeError(
                    f"the server returned a product for {len(product)} atoms"
                )
            return product

        with self._claim:
            if not batch:
                return []
            asks = any(self._asks_first(frame) for frame in batch)
            if asks or not (self._capabilities_known and self._server_has_hvp):
                self._ask_capabilities()
            if not self._server_has_hvp:
                raise PropertyNotImplementedError(
                    "RgpotRpcCalculator: the connected server potential has no "
                    "analytic Hessian-vector product"
                )
            return self._run_batch(batch, self._batch_flags(batch), send, read)

    def get_property(
        self,
        name: str,
        atoms: Any = None,
        allow_calculation: bool = True,
    ) -> Any:
        if name == "stress":
            with self._claim:
                self._ask_capabilities()
                if not self._server_has_stress:
                    raise PropertyNotImplementedError(
                        "RgpotRpcCalculator: the connected server potential "
                        "does not provide stress"
                    )
                frame = atoms if atoms is not None else self.atoms
                if frame is not None:
                    self._refuse_periodic(frame)
            self._stress_checked = True
            try:
                return super().get_property(name, atoms, allow_calculation)
            finally:
                self._stress_checked = False
        return super().get_property(name, atoms, allow_calculation)

    async def _check_server_protocol(
        self, required_minor: int, feature: str
    ) -> None:
        minor = getattr(self, "_server_protocol_minor", None)
        if minor is None:
            response = await self._pot.getCapabilities()
            capabilities = response.capabilities
            family = str(capabilities.protocolFamily)
            major = int(capabilities.protocolMajor)
            if family != PROTOCOL_FAMILY or major != PROTOCOL_MAJOR:
                raise RuntimeError(
                    f"RPC protocol {family!r} major {major} is not "
                    f"{PROTOCOL_FAMILY!r} major {PROTOCOL_MAJOR}"
                )
            minor = int(capabilities.protocolMinor)
            self._server_protocol_minor = minor
        if minor < required_minor:
            raise ProtocolMinorMismatchError(
                feature, required_minor, minor, PROTOCOL_MINOR
            )

    @property
    def energy_stochastic(self) -> bool:
        """Whether the server declares its energy a statistical estimate."""
        return bool(getattr(self, "_server_energy_stochastic", False))

    def get_energy_uncertainty(self, atoms: Any = None) -> float:
        """One standard error of the energy, in eV.

        For a fitted model it is the standard deviation of the predicted
        energy, and for a server that states none it is zero. The energy is
        evaluated first when ``atoms`` has no current result.
        """
        self.get_potential_energy(atoms)
        return float(self.results.get("energy_uncertainty", 0.0))

    def get_energy_samples(self, atoms: Any = None) -> int:
        """Effective independent samples behind the energy; zero when the
        energy is not sampled."""
        self.get_potential_energy(atoms)
        return int(self.results.get("energy_samples", 0))

    def get_engine_message(self, atoms: Any = None) -> str:
        """What an engine library said with the current result.

        One line ``<engine>: <message>`` for each message, and an empty text
        when the engine said nothing or the server is too old to tell. The
        energy is evaluated first when ``atoms`` has no current result.
        """
        self.get_potential_energy(atoms)
        return str(self.results.get("engine_message", ""))

    def select_orbitals(self, key: int) -> None:
        """Select the image or bead whose orbitals following calls use."""
        self._orbital_key = int(key)

    def calculate(
        self,
        atoms: Any = None,
        properties: Any = ("energy",),
        system_changes: Any = all_changes,
    ) -> None:
        wanted = set(properties)
        wants_stress = "stress" in wanted
        wants_forces = "forces" in wanted
        with self._claim:
            frame = self.atoms if atoms is None else atoms
            asked = (
                not self._capabilities_known
                or (frame is not None and self._asks_first(frame))
                or (wants_stress and not self._stress_checked)
                or (wants_forces and not self._server_has_forces)
            )
            if asked:
                self._ask_capabilities()
            super().calculate(atoms, properties, system_changes)
            frame = self.atoms
            if frame is None:
                raise RuntimeError("RgpotRpcCalculator: ASE provided no atoms frame")
            if wants_forces and not self._server_has_forces:
                raise PropertyNotImplementedError(_NO_FORCES)
            fully_periodic = _fully_periodic_cell(frame)
            if wants_stress and not self._server_has_stress:
                raise PropertyNotImplementedError(
                    "RgpotRpcCalculator: the connected server potential "
                    "does not provide stress"
                )
            if wants_stress and not fully_periodic:
                raise PropertyNotImplementedError(
                    "RgpotRpcCalculator: stress requires a fully periodic "
                    "three-dimensional cell"
                )
            box = _request_box(frame)
            periodic = self._periodic_flags(frame)
            orbital_key = frame.info.get("rgpot_orbital_key", self._orbital_key)
            try:
                evaluated = self._loop.run_until_complete(
                    self._calculate_async(
                        frame.positions,
                        frame.numbers,
                        box,
                        orbital_key,
                        periodic=periodic,
                        request_stress=wants_stress,
                        accept_stress=self._server_has_stress and fully_periodic,
                    )
                )
            except (
                PropertyNotImplementedError,
                CalculatorError,
                ProtocolMinorMismatchError,
            ):
                raise
            except Exception as exc:  # noqa: BLE001
                self._capabilities_known = False
                raise RuntimeError("RgpotRpcCalculator: RPC calculate failed") from exc
            unasked_stress = "stress" in evaluated and not wants_stress
            if not asked and (
                unasked_stress or ("forces" in evaluated) != self._server_has_forces
            ):
                self._ask_capabilities()
                self._refuse_periodic(frame)
                if unasked_stress and not self._server_has_stress:
                    del evaluated["stress"]
                if wants_forces and "forces" not in evaluated:
                    raise PropertyNotImplementedError(_NO_FORCES)
            self.results = evaluated

_register_calculator("rgpot_rpc", RgpotRpcCalculator)
