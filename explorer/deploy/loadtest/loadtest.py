"""Load test of the explorer: many simulated visitors in headless browsers (Playwright).

Streamlit talks to the browser over a WebSocket and reruns the page script on every click,
so plain HTTP load tools measure nothing useful. This script drives real browsers instead:
each visitor opens the explorer, clicks through the pages a typical visit uses, looks up one
PDB entry, and measures how long every step takes until the app is idle again.

Run it from another machine than the server (the browsers need the CPU), e.g.:

    uv run --with playwright python -m playwright install chromium
    uv run --with playwright python explorer/deploy/loadtest/loadtest.py \\
        https://staging.example.org --visitors 200 --ramp 120 --out run-200.csv

About 20 visitors fit into one browser process (``--per-browser``); one visitor needs about
100 MB of RAM on the testing machine. Watch the server meanwhile (``docker stats``, and
PostgreSQL's ``pg_stat_activity``); explorer/README.md, "Load test", has the procedure.
"""

from __future__ import annotations

import argparse
import asyncio
import csv
import random
import statistics
import time
from dataclasses import dataclass

#: The visit: sidebar pages in order; ``("pdb", code)`` types a PDB code on the PDB entry page.
JOURNEY: list[tuple[str, str]] = [
    ("page", "Molecules"),
    ("page", "Targets"),
    ("page", "PDB entry"),
    ("pdb", "1LYZ"),
    ("pdb", "1IEP"),
    ("page", "Entry links"),
    ("page", "Molecule links"),
    ("page", "Compare targets"),
    ("page", "Dashboard"),
]
PDB_CODES = ["1IEP", "2RH1", "3QRJ", "1LYZ", "1UBQ", "4HHB", "1O5M", "1NSG", "3LZM", "6LYZ"]


@dataclass
class Sample:
    visitor: int
    step: str
    seconds: float
    ok: bool
    error: str = ""


async def wait_idle(page, timeout_s: float) -> None:
    """Until Streamlit has finished the rerun a click started."""
    app = page.locator('[data-testid="stApp"]')
    try:  # the rerun may already be over before we look
        await app.and_(page.locator('[data-test-script-state="running"]')).wait_for(timeout=1_000)
    except Exception:  # noqa: BLE001
        pass
    await page.wait_for_function(
        """() => {
            const app = document.querySelector('[data-testid="stApp"]');
            return app && app.getAttribute('data-test-script-state') !== 'running';
        }""",
        timeout=timeout_s * 1000,
    )


async def step(page, visitor: int, name: str, action, timeout_s: float) -> Sample:
    start = time.perf_counter()
    try:
        await action()
        await wait_idle(page, timeout_s)
        error = await page.locator(
            '[data-testid="stException"], [data-testid="stAlertContentError"]'
        ).count()
        seconds = time.perf_counter() - start
        return Sample(visitor, name, seconds, error == 0, "error shown" if error else "")
    except Exception as exc:  # noqa: BLE001
        return Sample(visitor, name, time.perf_counter() - start, False, type(exc).__name__)


async def visit(browser, url: str, visitor: int, args, samples: list[Sample]) -> None:
    context = await browser.new_context(viewport={"width": 1400, "height": 900})
    page = await context.new_page()
    try:
        samples.append(
            await step(
                page,
                visitor,
                "open",
                lambda: page.goto(url, wait_until="domcontentloaded", timeout=args.timeout * 1000),
                args.timeout,
            )
        )
        for kind, value in JOURNEY:
            await asyncio.sleep(random.uniform(*args.think))  # a person reads the page
            if kind == "page":
                link = page.locator('[data-testid="stSidebarNav"]').get_by_text(value, exact=True)
                samples.append(await step(page, visitor, value, link.click, args.timeout))
            else:
                code = value if visitor % 2 else random.choice(PDB_CODES)
                box = page.get_by_label("PDB code")

                async def type_code(box=box, code=code):
                    await box.fill(code)
                    await box.press("Enter")

                samples.append(await step(page, visitor, "PDB lookup", type_code, args.timeout))
    finally:
        await context.close()


def report(samples: list[Sample], wall: float, visitors: int) -> None:
    names = list(dict.fromkeys(s.step for s in samples))
    print(f"{visitors} visitors, {len(samples)} steps in {wall:.0f} s")
    print(f"{'step':<18}{'n':>6}{'failed':>8}{'p50 s':>8}{'p95 s':>8}{'max s':>8}")
    for name in [*names, "all"]:
        rows = [s for s in samples if name in ("all", s.step)]
        times = sorted(s.seconds for s in rows if s.ok)
        failed = sum(not s.ok for s in rows)
        if times:
            p95 = times[min(len(times) - 1, int(0.95 * len(times)))]
            line = f"{statistics.median(times):>8.1f}{p95:>8.1f}{times[-1]:>8.1f}"
        else:
            line = f"{'-':>8}{'-':>8}{'-':>8}"
        print(f"{name:<18}{len(rows):>6}{failed:>8}{line}")


async def main(args) -> None:
    from playwright.async_api import async_playwright

    samples: list[Sample] = []
    start = time.perf_counter()
    async with async_playwright() as pw:
        n_browsers = max(1, -(-args.visitors // args.per_browser))
        browsers = [await pw.chromium.launch() for _ in range(n_browsers)]
        tasks = []
        for i in range(args.visitors):
            browser = browsers[i % n_browsers]
            tasks.append(asyncio.create_task(visit(browser, args.url, i, args, samples)))
            await asyncio.sleep(args.ramp / max(1, args.visitors))
        await asyncio.gather(*tasks)
        for browser in browsers:
            await browser.close()
    report(samples, time.perf_counter() - start, args.visitors)
    if args.out:
        with open(args.out, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["visitor", "step", "seconds", "ok", "error"])
            for s in samples:
                writer.writerow([s.visitor, s.step, f"{s.seconds:.3f}", s.ok, s.error])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("url", help="the explorer, e.g. https://staging.example.org")
    parser.add_argument("--visitors", type=int, default=20)
    parser.add_argument("--ramp", type=float, default=30, help="seconds until all have started")
    parser.add_argument("--per-browser", type=int, default=20, help="visitors per browser")
    parser.add_argument("--timeout", type=float, default=60, help="seconds per step")
    parser.add_argument(
        "--think",
        type=float,
        nargs=2,
        default=(2.0, 8.0),
        metavar=("MIN", "MAX"),
        help="seconds a visitor waits between steps (uniform)",
    )
    parser.add_argument("--out", help="CSV of every step")
    asyncio.run(main(parser.parse_args()))
