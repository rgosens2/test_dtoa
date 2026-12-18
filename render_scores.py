import sys
import json
import argparse
from pathlib import Path


#######################################
import os
import platform
import re
import shutil
import subprocess


def _slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", s.lower()).strip("-")


def get_cpu_slug() -> str:
    raw = ""
    if platform.system() == "Darwin":
        try:
            raw = subprocess.check_output(
                ["sysctl", "-n", "machdep.cpu.brand_string"],
                text=True,
                stderr=subprocess.DEVNULL,
            ).strip()
        except (OSError, subprocess.SubprocessError):
            pass
    elif os.path.exists("/proc/cpuinfo"):
        try:
            with open("/proc/cpuinfo", encoding="utf-8", errors="replace") as f:
                for line in f:
                    if line.startswith(("model name", "Hardware", "Processor")):
                        raw = line.split(":", 1)[1].strip()
                        break
        except OSError:
            pass
    elif platform.system() == "Windows":
        try:
            import winreg

            key = winreg.OpenKey(
                winreg.HKEY_LOCAL_MACHINE,
                r"HARDWARE\DESCRIPTION\System\CentralProcessor\0",
            )
            raw, _ = winreg.QueryValueEx(key, "ProcessorNameString")
            winreg.CloseKey(key)
        except Exception:
            pass

    raw = raw or platform.processor() or platform.machine() or "unknown"
    low = raw.lower()

    # Apple Silicon (e.g., "Apple M2", "Apple M3 Pro") -> "apple-m2", "apple-m3-pro"
    m = re.search(r"apple\s+(m\d+(?:\s+(?:pro|max|ultra))?)", low)
    if m:
        return _slug(f"apple-{m.group(1)}")

    # Intel / AMD common short forms
    m = re.search(r"(i[3579]-\d{4,5}[a-z]*|xeon|ryzen\s+\d+\s+\d{4}[a-z]*|epyc)", low)
    if m:
        return _slug(m.group(1))

    return _slug(raw) or "unknown-cpu"


def get_os_slug() -> str:
    sys_name = platform.system().lower()
    if sys_name == "darwin":
        rel = platform.mac_ver()[0]
        return f"macos{rel}" if rel else "macos"
    if sys_name == "windows":
        rel = platform.release()
        ver = platform.version()
        detail = rel or ver
        return f"windows{_slug(detail)}" if detail else "windows"
    if sys_name == "linux":
        info = platform.freedesktop_os_release()
        distro = _slug(info.get("id", ""))
        ver = _slug(info.get("version_id", ""))
        if distro and ver:
            return f"linux-{distro}{ver}"
        if distro:
            return f"linux-{distro}"
        return "linux"
    return _slug(sys_name) or "unknown-os"


def get_compiler_slug() -> str:
    compilers: tuple[str, ...] = ("clang++", "g++", "c++", "icpx", "cl")
    for exe in compilers:
        if not shutil.which(exe):
            continue
        try:
            args = [exe] if exe == "cl" else [exe, "--version"]
            res = subprocess.run(args, text=True, capture_output=True, timeout=5)
            out = (res.stdout or res.stderr or "").strip()
            if not out:
                continue

            first = out.splitlines()[0].lower()
            m_ver = re.search(r"(\d+\.\d+(?:\.\d+)?)", first)
            version = m_ver.group(1) if m_ver else ""

            if "clang" in first:
                return f"clang{version}"
            if "gcc" in first or "g++" in first:
                return f"gcc{version}"
            if "icpx" in first or "intel" in first:
                return f"icpx{version}"
            if "microsoft" in first or exe == "cl":
                return f"msvc{version}"
        except (OSError, subprocess.SubprocessError):
            continue

    return "unknown-compiler"


def get_env_tag() -> str:
    return f"{get_cpu_slug()}_{get_os_slug()}_{get_compiler_slug()}"

#######################################


DEFAULT_LABELS = ["zmij", "xjb", "schubfach", "null"]

SANS = "system-ui, -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif"


def generate_html(
    vals: list[float],
    labels: list[str] | None = None,
    title: str = "scores",
    unit: str = "ns",
    badge_text: str = "BENCHMARK VIEW",
) -> str:
    labels = labels or DEFAULT_LABELS
    peak = max((abs(v) for v in vals), default=0.0)
    #fastest = min(vals, default=0.0)
    fastest = min(vals[:-1], default=0.0) # do not include null

    rows = []
    for i, v in enumerate(vals):
        pct = int((abs(v) / peak) * 100) if peak > 0 else 0
        label = labels[i] if i < len(labels) else f"item_{i}"
        is_best = v == fastest and len(vals) > 0
        badge = (
            f' <span style="background:#0ea5e9;color:#06111a;font-family:{SANS};'
            f'font-size:10px;font-weight:600;padding:2px 7px;border-radius:999px;'
            f'margin-left:6px;letter-spacing:0.03em;">FASTEST</span>'
            if is_best
            else ""
        )
        bar_color = "#38bdf8" if is_best else "#3b82f6"
        row_bg = "rgba(59,130,246,0.08)" if i % 2 == 0 else "rgba(255,255,255,0.02)"

        rows.append(
            f'<tr style="background:{row_bg};">'
            f'<td style="padding:10px 12px;font-family:{SANS};font-weight:400;color:#94a3b8;border-bottom:1px solid rgba(148,163,184,0.16);">[{i}]</td>'
            f'<td style="padding:10px 14px;font-family:{SANS};font-weight:500;color:#f8fafc;border-bottom:1px solid rgba(148,163,184,0.16);">{label}{badge}</td>'
            f'<td style="padding:10px 14px;font-family:{SANS};font-weight:400;font-variant-numeric:tabular-nums;color:#93c5fd;text-align:right;white-space:nowrap;border-bottom:1px solid rgba(148,163,184,0.16);">{v:.2f} {unit}</td>'
            f'<td style="padding:10px 14px;width:280px;border-bottom:1px solid rgba(148,163,184,0.16);">'
            f'<div style="width:100%;height:18px;background:#0f172a;border:1px solid rgba(148,163,184,0.22);border-radius:999px;overflow:hidden;padding:2px;box-sizing:border-box;">'
            f'<div style="width:{pct}%;min-width:6px;height:100%;background:{bar_color};border-radius:999px;"></div>'
            f'</div>'
            f'</td>'
            f'</tr>'
        )

    return (
        f'<!DOCTYPE html><html><head><meta charset="utf-8"><title>{title}</title>'
        f'<style>body {{ font-family: {SANS}; font-weight: 400; -webkit-font-smoothing: antialiased; }}</style></head>'
        f'<body style="margin:0;padding:18px;background:#0b1120;color:#f8fafc;font-family:{SANS};font-weight:400;">'
        f'<div style="display:inline-block;border-radius:14px;padding:14px 16px;'
        f'background:#111827;border:1px solid rgba(59,130,246,0.35);'
        f'box-shadow:0 12px 32px rgba(0,0,0,0.45);">'
        f'{get_env_tag()}'
        f'<div style="display:flex;align-items:center;justify-content:space-between;gap:16px;margin-bottom:12px;">'
        f'<span style="font-family:{SANS};font-size:15px;font-weight:600;letter-spacing:0.02em;color:#60a5fa;">'
        f'{title} (n={len(vals)})</span>'
        f'<span style="font-family:{SANS};font-size:11px;font-weight:500;color:#93c5fd;'
        f'background:rgba(59,130,246,0.14);border:1px solid rgba(59,130,246,0.35);'
        f'padding:2px 8px;border-radius:999px;">{badge_text}</span>'
        f'</div>'
        f'<table style="border-collapse:collapse;width:auto;font-family:{SANS};">'
        f'<thead>'
        f'<tr style="text-align:left;color:#cbd5e1;font-size:11px;font-weight:500;text-transform:uppercase;letter-spacing:0.08em;'
        f'background:#1e293b;">'
        f'<th style="padding:10px 12px;font-weight:500;border-bottom:2px solid #3b82f6;border-top-left-radius:8px;">Idx</th>'
        f'<th style="padding:10px 14px;font-weight:500;border-bottom:2px solid #3b82f6;">Algorithm</th>'
        f'<th style="padding:10px 14px;font-weight:500;text-align:right;border-bottom:2px solid #3b82f6;">Time</th>'
        f'<th style="padding:10px 14px;font-weight:500;border-bottom:2px solid #3b82f6;border-top-right-radius:8px;">Bar</th>'
        f'</tr>'
        f'</thead>'
        f'<tbody>{"".join(rows)}</tbody>'
        f'</table>'
        f'</div>'
        f'</body></html>'
    )


def render_to_file(
    vals: list[float],
    output_path: str = "scores.html",
    labels: list[str] | None = None,
    title: str = "scores",
    unit: str = "ns",
) -> str:
    html = generate_html(vals=vals, labels=labels, title=title, unit=unit)
    out = Path(output_path)
    out.write_text(html, encoding="utf-8")
    return str(out.resolve())


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate benchmark HTML report from numeric scores.")
    parser.add_argument("-o", "--output", default="scores.html", help="Output HTML file path")
    parser.add_argument("-t", "--title", default="scores", help="Header title")
    parser.add_argument("-u", "--unit", default="ns", help="Measurement unit (default: ns)")
    parser.add_argument("-l", "--labels", nargs="*", default=None, help="Optional algorithm labels")
    parser.add_argument("--json", dest="json_payload", default=None, help="JSON string with values/labels/title")
    parser.add_argument("values", nargs="*", type=float, help="Numeric benchmark values")
    args = parser.parse_args()

    if args.json_payload:
        data = json.loads(args.json_payload)
        vals = [float(x) for x in data.get("values", [])]
        labels = data.get("labels", args.labels)
        title = data.get("title", args.title)
        unit = data.get("unit", args.unit)
    else:
        vals = args.values
        labels = args.labels
        title = args.title
        unit = args.unit

    if not vals:
        print("Error: no values provided.", file=sys.stderr)
        return 1

    written = render_to_file(vals=vals, output_path=args.output, labels=labels, title=title, unit=unit)
    print(f"Wrote {written}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())



