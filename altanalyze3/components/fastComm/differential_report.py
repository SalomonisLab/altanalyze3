"""Automatic fastComm Excel output. Selection uses the complete differential results."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd


def _select(frame, metric, alpha):
    col = {"rawp": "raw_p", "adjp": "native_q"}[metric]
    for name in ("raw_p", "native_q"):
        values = pd.to_numeric(frame[name], errors="raise")
        if (values.notna() & ~values.between(0, 1)).any():
            raise ValueError(f"Invalid probability in {name}")
    selected = frame.loc[pd.to_numeric(frame[col]).lt(alpha)].copy()
    selected[col] = pd.to_numeric(selected[col])
    return selected.sort_values([col, "receiver", "sender", "ligand", "receptor"], kind="stable")


def write_report(path, screens, *, metric, alpha, context="", reference=None):
    """One sheet per screen, optionally with separate unfiltered reference sheets."""
    import xlsxwriter

    if metric not in ("rawp", "adjp") or not 0 < alpha <= 1:
        raise ValueError("Expected rawp or adjp and 0 < alpha <= 1")
    path = Path(path)
    summary, tables = [], {}
    for name, source in screens.items():
        hits = _select(source, metric, alpha)
        summary.append((name, len(source), int(source.raw_p.notna().sum()),
                        int(source.native_q.notna().sum()), len(hits)))
        tables[name] = hits
    overview = pd.DataFrame(summary, columns=["Screen", "Input rows", "Raw P available",
                                              "Adjusted P recorded", "Passing"])
    overview["Criterion"] = f"{metric} < {alpha:g}"
    # Never partially replace a report or convert labels into formulas/links.
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as temp:
        output = Path(temp) / path.name
        with xlsxwriter.Workbook(str(output), {"constant_memory": True, "tmpdir": temp,
                                 "strings_to_urls": False, "strings_to_formulas": False}) as book:
            head = book.add_format({"bold": True, "font_color": "#FFFFFF", "bg_color": "#203E56",
                                    "valign": "vcenter"})
            note = book.add_format({"font_color": "#25455B", "text_wrap": True, "valign": "vcenter"})
            num = book.add_format({"num_format": "0.000000"})
            prob = book.add_format({"num_format": "[<0.0001]0.000E+00;0.000000"})
            for name, frame in [("Summary", overview), *tables.items(), *(reference or {}).items()]:
                for start in range(0, max(1, len(frame)), 1048575):
                    part = frame.iloc[start:start + 1048575]
                    title = name if not start else name[:24] + f" {start//1048575+1}"
                    sheet = book.add_worksheet(title)
                    sheet.freeze_panes(1, 0 if name == "Summary" else 2)
                    sheet.hide_gridlines(2)
                    sheet.set_row(0, 24)
                    sheet.set_tab_color("#326884" if name in tables else "#78A8A2")
                    formats = []
                    for j, key in enumerate(part.columns):
                        sheet.write_string(0, j, key.replace("_", " "), head)
                        width = max(len(key)+5, 19)
                        if key in ("sender", "receiver", "ligand", "receptor", "gene", "interaction"):
                            width = min(65, max(width, int(part[key].astype(str).str.len().max())+3 if len(part) else 26))
                        sheet.set_column(j, j, width)
                        formats.append(prob if key in ("raw_p", "native_q") else
                                       num if pd.api.types.is_float_dtype(part[key]) else None)
                    for i, row in enumerate(part.itertuples(index=False, name=None), 1):
                        for j, value in enumerate(row):
                            if pd.isna(value):
                                continue
                            if sheet.write(i, j, value, formats[j]) != 0:
                                raise ValueError(f"Excel cannot store {name} row {i} column {j}")
                    if name == "Summary":
                        for i, line in enumerate(context.splitlines(), len(part)+2):
                            sheet.set_row(i, 34)
                            sheet.merge_range(i, 0, i, len(part.columns)-1, line, note)
                    elif len(part):
                        sheet.autofilter(0, 0, len(part), len(part.columns)-1)
        output.replace(path)
    return overview


def write_store(path, store, *, use_rawp, alpha):
    """The per-population store retains statistics before DEG fold/display filters."""
    metric = "rawp" if use_rawp else "adjp"
    blocks = []
    for state, df in store["per_population_deg"].items():
        # Parse once per retained interaction, without discarding any matrix rows.
        sub = df.copy()
        if sub.empty:
            continue
        fields = sub.index.to_series().str.extract(r"^(.+?)\|(.+?)->(.+)$")
        if fields.isna().any().any():
            raise ValueError(f"Unrecognized fastComm identifier in {state}")
        sub["receiver"] = state
        sub[["sender", "ligand", "receptor"]] = fields.to_numpy()
        blocks.append(sub.reset_index().rename(columns={"pval": "raw_p", "fdr": "native_q"}))
    front = ["sender", "receiver", "ligand", "receptor", "raw_p", "native_q"]
    df = pd.concat(blocks, ignore_index=True) if blocks else pd.DataFrame(columns=front)
    return write_report(path, {"Predictions": df[front + [c for c in df if c not in front]]},
                        metric=metric, alpha=alpha, context=(
        "Input rows count the native receiver matrices including structural zeros. Only the P cutoff selects predictions.\n"
        "Means and log2fc use the native differential transformation. The native q column retains the original adjustment."))
