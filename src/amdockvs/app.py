from __future__ import annotations

import argparse
import contextlib
import os
import sys
from pathlib import Path
from typing import TYPE_CHECKING, Sequence

if TYPE_CHECKING:
    # Kept out of module import time: pulling in the runtime (MolSuite, executors) here would
    # delay the splash by ~2s. It's imported inside main() only after the splash is on screen.
    from amdockvs.runtime import AMDockVSRuntime


def _splash_disabled() -> bool:
    return (
            os.environ.get("QT_QPA_PLATFORM", "").strip().lower() == "offscreen"
            or os.environ.get("AMDOCK_DISABLE_SPLASH", "").strip().lower() in {"1", "true", "yes", "on"}
    )


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="amdockvs")
    parser.add_argument("-pi", "--project-id", help="UUID of the project to open at start-up.")
    parser.add_argument("-pp", "--project-path", help="Path of the project to open at start-up.")
    parser.add_argument("--tutorial", choices=["simple-docking"], help="Start the guided docking tutorial.")
    parser.add_argument("--delete-project-id", help=argparse.SUPPRESS)  # set by restart(), see below
    return parser


_restart_args: list[str] | None = None


def restart(window, *args: str) -> None:
    """Hot restart: close `window`, shut the runtime down as on exit, then re-exec in this process.

    How the app switches project and deletes the one it has open: a fresh process holds no
    project state, so nothing has to be torn down view by view.
    """
    global _restart_args
    from PySide6.QtWidgets import QApplication

    _restart_args = list(args)
    # An import preview can defer closing until its worker finishes. Let that close
    # complete before leaving the event loop and shutting the runtime down.
    if window.close():
        QApplication.quit()


def _delete_project(runtime: AMDockVSRuntime, project_id: str) -> None:
    from ms_flow.api import ProjectCatalogBackend

    backend = ProjectCatalogBackend(app_id_filter=runtime.app_id, discover_apps=False,
                                    app_modules=["amdockvs.manifest"])
    try:
        backend.delete_projects([project_id], delete_files=True)
    finally:
        backend.shutdown()


def freeze_log() -> Path:
    from amdockvs.core.home import amdock_home

    return amdock_home() / "logs" / "freeze_stacks.log"


def install_freeze_watchdog(qt_app, *, stall_seconds: float | None = None):
    """Dump every thread's Python stack to :func:`freeze_log` while the GUI thread is stuck.

    A frozen window can't be inspected from outside here (``ptrace_scope=1`` blocks py-spy
    and gdb), so the app reports itself: a 250 ms timer re-arms ``faulthandler``'s timeout,
    which fires from a C thread -- so it still dumps when a worker thread holds the GIL, the
    case a Python watchdog thread would sit out. One dump per stall. ``AMDOCK_FREEZE_SECONDS``
    sets the threshold (default 10; 1 catches short hitches). ``kill -USR1 <pid>`` forces a
    dump too (POSIX only: Windows has neither SIGUSR1 nor ``faulthandler.register``).
    Returns the timer -- Qt drops timers that nobody holds.
    """
    import faulthandler
    import signal

    from PySide6.QtCore import QTimer

    if stall_seconds is None:
        stall_seconds = float(os.environ.get("AMDOCK_FREEZE_SECONDS") or 10.0)
    path = freeze_log()
    path.parent.mkdir(parents=True, exist_ok=True)
    log = open(path, "a", buffering=1)  # noqa: SIM115 - lives as long as the app
    if hasattr(faulthandler, "register"):
        faulthandler.register(signal.SIGUSR1, file=log, all_threads=True)

    def rearm() -> None:
        faulthandler.dump_traceback_later(stall_seconds, file=log, exit=False)

    timer = QTimer(qt_app)
    timer.setInterval(250)
    timer.timeout.connect(rearm)
    timer.start()
    rearm()
    return timer


def install_gui_lag_log(qt_app, *, stall_ms: float = 100):
    """How late the GUI thread runs, to ``logs/gui_lag.jsonl``: called as the event loop starts,
    so the start-up (imports, the window being built behind the splash) does not count.

    A 20 ms timer measures how late each tick comes. A line a minute gives p50/p99/max in ms and
    when the worst was; each stall of ``stall_ms`` or more gets a line of its own, with how much
    of it the garbage collector took (``gc_ms``). Where the rest went is py-spy's to say, from
    outside: reading another thread's stack from inside the app crashed it, by faulthandler and by
    ``sys._current_frames`` alike (2026-11). Returns the timer -- Qt drops timers that nobody holds.
    """
    import collections
    import gc
    import json
    import time

    from PySide6.QtCore import QTimer

    path = freeze_log().with_name("gui_lag.jsonl")
    path.parent.mkdir(parents=True, exist_ok=True)
    log = open(path, "a", buffering=1)  # noqa: SIM115 - lives as long as the app
    late: list[tuple[float, float]] = []  # (ms late, when)
    last = [time.monotonic(), time.time()]  # the last tick; when this minute began
    collected: collections.deque = collections.deque(maxlen=1000)  # (monotonic at the end, ms)
    started = [0.0]

    def on_gc(phase: str, info: dict) -> None:
        if phase == "start":
            started[0] = time.monotonic()
        elif (ms := (time.monotonic() - started[0]) * 1000) >= 5:
            collected.append((time.monotonic(), ms))

    def at(wall: float) -> str:
        return time.strftime("%H:%M:%S", time.localtime(wall)) + f".{int(wall % 1 * 1000):03d}"

    def flush() -> None:
        if late:
            ms = sorted(m for m, _ in late)
            worst = max(late)
            log.write(json.dumps({
                "at": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(last[1])), "ticks": len(ms),
                "p50_ms": round(ms[len(ms) // 2], 1), "p99_ms": round(ms[int(len(ms) * 0.99)], 1),
                "max_ms": round(worst[0], 1), "max_at": at(worst[1]),
            }) + "\n")
        late.clear()
        last[1] = time.time()

    def measure() -> None:
        now = time.monotonic()
        ms = max(0.0, (now - last[0]) * 1000 - 20)
        late.append((ms, time.time()))
        if ms >= stall_ms:
            log.write(json.dumps({
                "stall_ms": round(ms, 1), "at": at(time.time() - ms / 1000),
                "gc_ms": round(sum(m for t, m in list(collected) if last[0] < t <= now), 1),
            }) + "\n")
        last[0] = now
        if time.time() - last[1] >= 60:
            flush()

    timer = QTimer(qt_app)
    timer.setInterval(20)
    timer.timeout.connect(measure)
    qt_app.aboutToQuit.connect(flush)
    gc.callbacks.append(on_gc)
    timer.start()
    return timer


def use_en_us_numbers() -> None:
    """One number format whatever the OS locale: 18.93, never 18,93.

    Qt widgets read QLocale's default, which follows LC_NUMERIC. QApplication() also calls
    setlocale(LC_ALL, ""), so in-process C/C++ code (strtod and the like) would parse
    "18.93" as 18 under a comma locale. Reset both, after QApplication() and before any widget.
    """
    import locale

    from PySide6.QtCore import QLocale

    QLocale.setDefault(QLocale(QLocale.Language.English, QLocale.Country.UnitedStates))
    locale.setlocale(locale.LC_NUMERIC, "C")


def _open_startup_project(runtime: AMDockVSRuntime, *, project_id: str | None, project_path: str | None) -> None:
    if project_id and project_path:
        raise ValueError("Use --project-id or --project-path, not both.")
    if project_id:
        runtime.open_project(project_id)
        return
    if not project_path:
        return
    path = Path(project_path).expanduser().resolve()
    project = runtime.workspace.find_project(folder=path)
    if project is None:
        raise ValueError(f"No AMDockVS project is registered at: {path}")
    runtime.open_project(project.id)


def main(argv: Sequence[str] | None = None) -> int:
    import time
    start = time.time()
    parser = build_arg_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)

    # Native file dialogs: our conda Qt ships the theme plugins but leaves QT_QPA_PLATFORMTHEME
    # unset, so Qt loads no platform theme and falls back to its own (non-native) dialog. Route
    # dialogs through the xdg-desktop-portal (D-Bus to the running GTK portal) — the gtk3 plugin
    # can't be linked here (conda libpangoft2 vs harfbuzz symbol clash), but the portal needs
    # none of that. Overridable, and skipped for offscreen tests. Must precede QApplication().
    if not os.environ.get("QT_QPA_PLATFORMTHEME") and \
            os.environ.get("QT_QPA_PLATFORM", "").strip().lower() != "offscreen":
        os.environ["QT_QPA_PLATFORMTHEME"] = "xdgdesktopportal"
    # Wayland sessions (Ubuntu 26.04 default) spew errors with PyMOL's GL widget and docks:
    # prefer XWayland, falling back to Wayland where xcb is missing (needs libxcb-cursor0).
    if sys.platform.startswith("linux") and os.environ.get("WAYLAND_DISPLAY") \
            and os.environ.get("DISPLAY") and not os.environ.get("QT_QPA_PLATFORM"):
        os.environ["QT_QPA_PLATFORM"] = "xcb;wayland"
    # Engine threads share the GIL with the GUI thread; every Qt call that releases it then
    # waits up to the switch interval to get it back. 5 ms → 1 ms cut a 200-row table update
    # under 3 busy threads from ~0.2-0.45 s to ~0.03 s.
    sys.setswitchinterval(0.001)

    from PySide6.QtCore import QCoreApplication, Qt
    from PySide6.QtWidgets import QApplication

    qt_app = QApplication.instance()
    owns_app = qt_app is None
    if qt_app is None:
        if (
            os.environ.get("QT_QPA_PLATFORM", "").strip().lower() != "offscreen"
            and os.environ.get("AMDOCK_DISABLE_PYMOL", "").strip().lower() not in {"1", "true", "yes", "on"}
        ):
            from ms_components.opengl import prepare_pymol_opengl

            try:
                prepare_pymol_opengl()
            except RuntimeError as exc:
                print(str(exc), file=sys.stderr)
                return 1
        # PyMOL is rendered by a QOpenGLWidget. Moving a dock between this main
        # window and a native top-level window otherwise destroys that widget's
        # OpenGL context while PyMOL still owns resources created in it. The next
        # pymol.draw() can then abort the whole process in native code. Qt must be
        # told to preserve/share GUI OpenGL contexts before QApplication exists.
        QCoreApplication.setAttribute(
            Qt.ApplicationAttribute.AA_ShareOpenGLContexts,
            True,
        )
        qt_app = QApplication(["amdockvs"])
    use_en_us_numbers()
    from amdockvs.core import rdkit_log

    rdkit_log.install(rotate=True)  # RDKit to rdkit.log, not to the console
    watchdog = install_freeze_watchdog(qt_app)  # noqa: F841 - the timer must outlive this scope

    # Ctrl+C / kill in the terminal: the default handlers would raise inside whatever Python slot
    # the watchdog timer happens to be running, leaving the process half-dead. Leave the event loop
    # instead, so the `finally` below still shuts the runtime down.
    import signal
    for _sig in (signal.SIGINT, signal.SIGTERM):
        signal.signal(_sig, lambda *_: qt_app.quit())

    from ms_components.theme import apply_theme
    from ms_components.wheel import install_shift_hscroll, uninstall_shift_hscroll

    from amdockvs.ui.common.theme import saved_base_font_pt, saved_theme_name
    from amdockvs.ui.resources.icons.themed import shutdown_themed_icons
    apply_theme(saved_theme_name(), qt_app,
                base_font_pt=saved_base_font_pt())  # ribbon recolor follows in main_window; live switch via Theme menu
    install_shift_hscroll(qt_app)  # Shift+wheel = horizontal, as in the browser/GTK
    from amdockvs.ui.common.tooltips import install as wrap_long_tooltips

    wrap_long_tooltips(qt_app)  # Qt wraps a plain tooltip only past the screen's width

    print("Creating splash...", time.time() - start)
    splash = None
    if not _splash_disabled():
        from amdockvs.ui.shell.splash import create_splash
        print("Creating splash 2...", time.time() - start)
        splash = create_splash()

    if splash is not None:
        splash.status("Starting engine...")
    print("Starting engine WITHOUT IMPORTS...", time.time() - start)

    from amdockvs.runtime import AMDockVSRuntime
    # pyarrow imports pandas at its first array (its pandas checks); without this, a reader thread
    # pays it (~0.2 s, ~1.4 s contended) while the window paints, holding the GIL.
    with contextlib.suppress(ImportError):
        import pandas  # noqa: F401
    print("Starting engine...", time.time() - start)
    # The tables read in a process of their own; MSFLOW_READ_HOST=engine puts them back with the engine.
    runtime = AMDockVSRuntime(
        read_host=os.environ.get("MSFLOW_READ_HOST") or ("process" if os.name == "posix" else "engine"))
    startup_error: Exception | None = None
    try:
        if splash is not None:
            splash.status("Opening project...")
        try:
            if args.delete_project_id:
                _delete_project(runtime, args.delete_project_id)
            _open_startup_project(
                runtime,
                project_id=args.project_id,
                project_path=args.project_path,
            )
        except Exception as exc:
            startup_error = exc

        if splash is not None:
            splash.status("Loading interface...")
        from amdockvs.ui.main_window import AMDockVSMainWindow

        window = AMDockVSMainWindow(runtime=runtime)
        window.showMaximized()
        # Bring the window to front and let it paint NOW, so it sits maximized behind the
        # (always-on-top) splash — PyCharm-style — instead of only appearing when the splash closes.
        window.raise_()
        window.activateWindow()
        print("Loading interface...", time.time() - start)
        if splash is not None:
            qt_app.processEvents()
            splash.status("Preparing tools...")
        window.tools.warm_up()  # the first click on a tool then only flips a page
        if splash is not None:
            splash.raise_()
            splash.finish(window)
            print('splash finished', time.time() - start)
        if startup_error is not None:
            from PySide6.QtWidgets import QMessageBox

            QMessageBox.warning(window, "Open Project", f"Could not open the startup project:\n{startup_error}")
        elif args.tutorial:
            from PySide6.QtCore import QTimer
            from amdockvs.ui.docking_tutorial import start_simple_docking_tutorial

            QTimer.singleShot(0, lambda: start_simple_docking_tutorial(window))
        if os.environ.get("AMDOCK_GUI_LAG") == "1":
            lag = install_gui_lag_log(qt_app)  # noqa: F841 - the timer must outlive this scope
        return qt_app.exec()
    finally:
        try:
            uninstall_shift_hscroll(qt_app)
            shutdown_themed_icons(qt_app)
        finally:
            # A panel read already in the project's database has to come out of it before the
            # runtime closes that database under it; waiting is bounded, so a read that never
            # returns delays the exit rather than preventing it.
            from amdockvs.ui.catalog.common import shutdown_depiction_pool
            from amdockvs.ui.common.async_query import drain_async_reads

            if drain_async_reads(10_000):
                # execv replaces Python before its process-pool finalizers can run.
                shutdown_depiction_pool()
            else:
                print("Closing with a background read still running.", file=sys.stderr)
            runtime.shutdown()
            if owns_app:
                qt_app.quit()
            if _restart_args is not None:
                sys.stdout.flush()
                os.execv(sys.executable, [sys.executable, "-m", "amdockvs", *_restart_args])
