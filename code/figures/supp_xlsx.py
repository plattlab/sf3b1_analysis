"""Supplementary-table workbook writer: Helvetica 10 everywhere, gene names stored as text, A4 pages.

- Every cell (and the workbook's Normal style) is Helvetica 10; the header row is bold, wrapped, with a bottom rule.
- Text columns are written as strings with the '@' (text) number format, so Excel never turns a gene name such as
  SEPT9 / MARCH1 / DEC1 into a date or number (that conversion happens when a CSV/TSV is opened or a cell is typed
  in, never for a string stored in an .xlsx). Ship the .xlsx; the TSV copies are for scripts.
- Page setup: A4, given orientation, 1 cm side margins, print scale fixed at 100 % (no fit-to-page, which would
  shrink the font below 10 pt), the header row repeated on every printed page, so long tables run over many pages
  but never split across page width. The column widths are checked against the printable width and the write is
  refused if they do not fit.
"""
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, Side
from openpyxl.utils import get_column_letter

FONT_NAME, FONT_SIZE = "Helvetica", 10
_A4_CM = {"portrait": 21.0, "landscape": 29.7}
SIDE_MARGIN_CM = 1.0


def col_px(width):
    """Excel column width (characters of the Normal font's digit, ~7 px at 10-11 pt) -> pixels at 96 dpi."""
    return int(width * 7 + 5)


def printable_px(orientation):
    return int((_A4_CM[orientation] - 2 * SIDE_MARGIN_CM) / 2.54 * 96)


def write_workbook(path, sheets):
    """sheets: list of dicts with keys
         name, df (pandas DataFrame; its columns are written in order, the index is not written),
         widths {col: width} (every column), orientation 'portrait' | 'landscape',
         text_cols [cols written as text], numfmt {col: Excel number format}, wrap_cols [cols wrapped],
         bold_mask {col: boolean Series aligned to df} (optional: bold those cells), freeze (cell, default 'A2').
    """
    wb = Workbook()
    wb.remove(wb.active)
    normal = [s for s in wb._named_styles if s.name == "Normal"][0]
    normal.font = Font(name=FONT_NAME, size=FONT_SIZE)
    f_body, f_head = Font(name=FONT_NAME, size=FONT_SIZE), Font(name=FONT_NAME, size=FONT_SIZE, bold=True)
    f_bold = Font(name=FONT_NAME, size=FONT_SIZE, bold=True)
    rule = Border(bottom=Side(style="thin"))
    for sp in sheets:
        df, name = sp["df"], sp["name"]
        widths, orient = sp["widths"], sp.get("orientation", "portrait")
        missing = [c for c in df.columns if c not in widths]
        assert not missing, f"{name}: no width for {missing}"
        total, avail = sum(col_px(widths[c]) for c in df.columns), printable_px(orient)
        if total > avail:
            raise SystemExit(f"{name}: columns are {total} px wide, A4 {orient} prints {avail} px at 100 %")
        text_cols, numfmt = set(sp.get("text_cols", [])), sp.get("numfmt", {})
        wrap_cols, bold_mask = set(sp.get("wrap_cols", [])), sp.get("bold_mask", {})
        ws = wb.create_sheet(name)
        for j, c in enumerate(df.columns, start=1):
            h = ws.cell(row=1, column=j, value=str(c))
            h.font, h.border = f_head, rule
            h.alignment = Alignment(wrap_text=True, vertical="bottom")
            ws.column_dimensions[get_column_letter(j)].width = widths[c]
        al_wrap = Alignment(wrap_text=True, vertical="top")
        al_top = Alignment(vertical="top")
        cols = list(df.columns)
        masks = {c: bold_mask[c].to_numpy() for c in bold_mask}
        for i, row in enumerate(df.itertuples(index=False), start=2):
            for j, (c, v) in enumerate(zip(cols, row), start=1):
                if v is None or (isinstance(v, float) and v != v):
                    v = None
                elif c in text_cols:
                    v = str(v)
                elif hasattr(v, "item"):                       # numpy scalar -> python
                    v = v.item()
                cell = ws.cell(row=i, column=j, value=v)
                if c in text_cols:
                    cell.data_type = "s"
                    cell.number_format = "@"
                elif c in numfmt:
                    cell.number_format = numfmt[c]
                cell.font = f_bold if (c in masks and bool(masks[c][i - 2])) else f_body
                cell.alignment = al_wrap if c in wrap_cols else al_top
        ws.freeze_panes = sp.get("freeze", "A2")
        ws.print_title_rows = "1:1"
        ws.page_setup.paperSize = ws.PAPERSIZE_A4
        ws.page_setup.orientation = orient
        ws.page_setup.scale = 100
        ws.sheet_properties.pageSetUpPr.fitToPage = False
        m = SIDE_MARGIN_CM / 2.54
        ws.page_margins.left = ws.page_margins.right = m
        ws.page_margins.top = ws.page_margins.bottom = 1.5 / 2.54
        ws.page_margins.header = ws.page_margins.footer = 0.6 / 2.54
        ws.oddFooter.center.text = "&A, page &P of &N"
        ws.oddFooter.center.font = FONT_NAME
        ws.oddFooter.center.size = FONT_SIZE
        print(f"  {name}: {len(df)} rows x {len(cols)} columns, {total} of {avail} px ({orient})", flush=True)
    wb.save(path)


def readme_sheet(df):
    """README: item | description, portrait, descriptions wrapped."""
    return {"name": "README", "df": df, "widths": {"item": 20, "description": 76}, "orientation": "portrait",
            "text_cols": list(df.columns), "wrap_cols": list(df.columns)}
