"""The repository's lattice viewer (simulators/visualise) inside a notebook.

Each viewer is one self-contained page in an iframe, built the way open-viewer.sh builds it,
so several can sit next to each other.
"""

import html

from IPython.display import HTML, display

from peptide_al.paths import SIMULATORS_DIRECTORY

VIEWER_DIRECTORY = SIMULATORS_DIRECTORY / "visualise"

# main's max-width in lattice-viewer.css; the full viewer adds its 24 px body margin on each side.
# Wider than this, the page is only empty background
COMPACT_VIEWER_WIDTH = 1000
FULL_VIEWER_WIDTH = 1048


def lattice_viewer_page(files: dict[str, str], *, compact: bool = False) -> str:
    """The viewer as one HTML page, with the files ({file name: text}) in it, as open-viewer.sh writes it.

    The file names decide how the viewer reads each file (.pdb, .tsv, statsTable*.txt, design.out, result.json).
    compact: only the 3D view, filling the page, with the hover readout on top of it.
    """
    page = (VIEWER_DIRECTORY / "lattice-viewer.html").read_text()
    css = (VIEWER_DIRECTORY / "lattice-viewer.css").read_text()
    js = (VIEWER_DIRECTORY / "lattice-viewer.js").read_text()

    # The CSS and JS in place of the tags that load them, so the page needs no other file
    page = page.replace('<link rel="stylesheet" href="lattice-viewer.css">', f"<style>\n{css}</style>", 1)
    page = page.replace('<script src="lattice-viewer.js"></script>', f"<script>\n{js}</script>", 1)

    # On start, the viewer loads every <pre data-name="..."> in the page.
    # Escaping keeps the file's text from being read as HTML
    embedded_files = "".join(
        f'<pre hidden data-name="{html.escape(name)}">{html.escape(text)}</pre>\n' for name, text in files.items()
    )
    page = page.replace("<!-- files:", embedded_files + "<!-- files:", 1)

    if compact:
        page = page.replace('<html lang="en">', '<html lang="en" class="compact">', 1)

    return page


def viewer_iframe(page: str, height: int, width: int) -> str:
    """HTML for one viewer page in an iframe, centred, width pixels wide, or narrower if the notebook is."""
    iframe_style = f"display:block;margin:0 auto;width:100%;max-width:{width}px;height:{height}px;border:0"

    return f'<iframe srcdoc="{html.escape(page)}" style="{iframe_style}"></iframe>'


def viewer_row(pdbs: dict[str, str], height: int = 900, width: int = COMPACT_VIEWER_WIDTH) -> None:
    """Show structures ({label: PDB text}) in one row, each in its own compact viewer under its label."""
    frames = "".join(
        f'<div style="flex:1;min-width:0;text-align:center"><b>{html.escape(label)}</b>'
        f"{viewer_iframe(lattice_viewer_page({f'{label}.pdb': pdb}, compact=True), height, width)}</div>"
        for label, pdb in pdbs.items()
    )

    display(HTML(f'<div style="display:flex;gap:12px">{frames}</div>'))


def full_viewer(files: dict[str, str], height: int, width: int = FULL_VIEWER_WIDTH) -> None:
    """Show the whole viewer (controls, contacts timeline and numbers) for one run's files ({file name: text})."""
    # In a <div>: IPython warns about HTML that starts with <iframe>
    display(HTML(f"<div>{viewer_iframe(lattice_viewer_page(files), height, width)}</div>"))


def full_viewer_row(files_by_label: dict[str, dict[str, str]], height: int, min_column_width: int = 360) -> None:
    """Show the whole viewer for several runs ({label: {file name: text}}) in one row, each under its label.
    When the columns would get narrower than min_column_width pixels, the row scrolls sideways instead."""
    columns = "".join(
        f'<div style="flex:1 0 {min_column_width}px;min-width:0;text-align:center"><b>{html.escape(label)}</b>'
        f"{viewer_iframe(lattice_viewer_page(files), height, FULL_VIEWER_WIDTH)}</div>"
        for label, files in files_by_label.items()
    )

    display(HTML(f'<div style="display:flex;gap:12px;overflow-x:auto">{columns}</div>'))
