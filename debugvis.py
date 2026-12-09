import lldb
from codelldb import create_webview

_webview = None

LABELS = ["zmij", "xjb", "schubfach", "null"]


def _get_double(val):
    if not val or not val.IsValid():
        return 0.0
    err = lldb.SBError()
    data = val.GetData()
    if data and data.IsValid():
        d = data.GetDouble(err, 0)
        if err.Success():
            return float(d)
    raw = val.GetValue()
    return float(raw) if raw is not None else 0.0


def render_scores(var_name="scores", count_name="count"):
    global _webview

    target = lldb.debugger.GetSelectedTarget()
    frame = target.GetProcess().GetSelectedThread().GetSelectedFrame()

    count = frame.FindVariable(count_name).GetValueAsSigned()
    arr = frame.FindVariable(var_name)

    vals = [_get_double(arr.GetChildAtIndex(i)) for i in range(count)]
    peak = max((abs(v) for v in vals), default=0.0)
    fastest = min(vals, default=0.0)

    sans = "system-ui,-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif"

    rows = []
    for i, v in enumerate(vals):
        pct = int((abs(v) / peak) * 100) if peak > 0 else 0
        label = LABELS[i] if i < len(LABELS) else f"item_{i}"
        is_best = v == fastest and len(vals) > 0
        badge = (
            f" <span style='background:#0ea5e9;"
            f"color:#06111a;font-family:{sans};font-size:10px;font-weight:800;padding:2px 7px;"
            f"border-radius:999px;margin-left:6px;letter-spacing:0.04em;'><!--FASTEST--></span>"
            if is_best
            else ""
        )
        bar_color = "#38bdf8" if is_best else "#3b82f6"
        row_bg = "rgba(59,130,246,0.08)" if i % 2 == 0 else "rgba(255,255,255,0.02)"

        rows.append(
            f"<tr style='background:{row_bg};'>"
            f"<td style='padding:10px 12px;font-family:{sans};color:#94a3b8;border-bottom:1px solid rgba(148,163,184,0.16);'>[{i}]</td>"
            f"<td style='padding:10px 14px;font-family:{sans};font-weight:700;color:#f8fafc;border-bottom:1px solid rgba(148,163,184,0.16);'>{label}{badge}</td>"
            f"<td style='padding:10px 14px;font-family:{sans};font-weight:600;font-variant-numeric:tabular-nums;color:#93c5fd;text-align:right;white-space:nowrap;border-bottom:1px solid rgba(148,163,184,0.16);'>{v:.2f} ns</td>"
            f"<td style='padding:10px 14px;width:280px;border-bottom:1px solid rgba(148,163,184,0.16);'>"
            f"<div style='width:100%;height:18px;background:#0f172a;border:1px solid rgba(148,163,184,0.22);border-radius:999px;overflow:hidden;padding:2px;box-sizing:border-box;'>"
            f"<div style='width:{pct}%;min-width:6px;height:100%;background:{bar_color};border-radius:999px;'></div>"
            f"</div>"
            f"</td>"
            f"</tr>"
        )

    doc = (
        f"<!DOCTYPE html><html><body style='"
        f"margin:0;padding:18px;"
        f"background:#0b1120;"
        f"color:#f8fafc;font-family:{sans};'>"
        f"<div style='display:inline-block;border-radius:14px;padding:14px 16px;"
        f"background:#111827;"
        f"border:1px solid rgba(59,130,246,0.35);"
        f"box-shadow:0 12px 32px rgba(0,0,0,0.45);'>"
        f"<div style='display:flex;align-items:center;justify-content:space-between;gap:16px;margin-bottom:12px;'>"
        f"<span style='font-family:{sans};font-size:15px;font-weight:800;letter-spacing:0.04em;color:#60a5fa;'>"
        f"{var_name} (n={len(vals)})</span>"
        f"<span style='font-family:{sans};font-size:11px;font-weight:600;color:#93c5fd;"
        f"background:rgba(59,130,246,0.14);border:1px solid rgba(59,130,246,0.35);"
        f"padding:2px 8px;border-radius:999px;'>BENCHMARK VIEW</span>"
        f"</div>"
        f"<table style='border-collapse:collapse;width:auto;font-family:{sans};'>"
        f"<thead>"
        f"<tr style='text-align:left;color:#cbd5e1;font-size:11px;text-transform:uppercase;letter-spacing:0.08em;"
        f"background:#1e293b;'>"
        f"<th style='padding:10px 12px;border-bottom:2px solid #3b82f6;border-top-left-radius:8px;'>Idx</th>"
        f"<th style='padding:10px 14px;border-bottom:2px solid #3b82f6;'>Algorithm</th>"
        f"<th style='padding:10px 14px;text-align:right;border-bottom:2px solid #3b82f6;'>Time</th>"
        f"<th style='padding:10px 14px;border-bottom:2px solid #3b82f6;border-top-right-radius:8px;'>Bar</th>"
        f"</tr>"
        f"</thead>"
        f"<tbody>{''.join(rows)}</tbody>"
        f"</table>"
        f"</div>"
        f"</body></html>"
    )

    if _webview is None:
        _webview = create_webview(doc, title="Variable Visualizer")
    else:
        _webview.set_html(doc)