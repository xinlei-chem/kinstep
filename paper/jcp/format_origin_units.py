"""Apply the JCP unit typography to existing FIG3, FIG4 and FIG5 Origin projects.

Run in a dedicated Origin 2024 batch process, which exits after export.
Store the pre-correction .opju files in source/ next to this script.
Products go to output/; inputs are never saved.
"""
import hashlib
import os
from pathlib import Path
import traceback

import originpro as op


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "output"
MINUS = "\u2212"
WIDTH_PX = {"FIG3": 2008, "FIG4": 2007, "FIG5": 1011}


def data_hashes():
    """Record every worksheet column and matrix in the open project."""
    hashes = {}
    for kind in ("w", "m"):
        for book in op.pages(kind):
            for sheet in book:
                if kind == "w":
                    values = [sheet.to_list(j) for j in range(sheet.cols)]
                else:
                    values = [sheet.obj.MatrixObjects(j).GetData() for j in range(sheet.depth)]
                hashes[sheet.lt_range()] = hashlib.sha256(repr(values).encode()).hexdigest()
    return hashes


def repair(name, log):
    assert op.open(str(ROOT / "source" / (name + ".opju")))
    graph = op.find_graph(name)
    original = data_hashes()
    counts = [len(layer.plot_list()) for layer in graph]
    labels = {}
    exponents = 0
    crossover = None
    # These graph pages store the editable titles and the legend in Lab objects.
    for i, layer in enumerate(graph):
        for item in layer.obj.GraphObjects:
            key = item.GetName()
            if not key.lower().startswith("lab"):
                continue
            obj = layer.label(key)
            old = obj.text
            new = old.replace(r"\+(-", r"\+(" + MINUS)
            if old != new:
                exponents += old.count(r"\+(-")
                obj.text = new
                labels[i, key] = new
                print(name, i + 1, key, ascii(new), file=log)
            if name == "FIG3" and old == "Order = 0.75":
                # Page coordinates in points for the accepted 17 cm layout.
                # The dotted crossover is at x = 312.6 pt.
                layer.activate()
                op.lt_exec(f"{key}.left=page.resx*316/72;{key}.top=page.resy*117/72;")
                crossover = (i, key)
    assert exponents == {"FIG3": 3, "FIG4": 8, "FIG5": 2}[name], (name, exponents)
    assert (crossover is not None) == (name == "FIG3")
    graph.activate()
    target = OUT / (name + ".opju")
    assert op.save(str(target)) and op.open(str(target))
    graph = op.find_graph(name)
    assert counts == [len(layer.plot_list()) for layer in graph] and original == data_hashes()
    for (i, key), new in labels.items():
        assert graph[i].label(key).text == new
    if crossover:
        i, key = crossover
        graph[i].activate()
        assert abs(op.lt_float(f"{key}.left*72/page.resx") - 316) < 0.2
        assert abs(op.lt_float(f"{key}.top*72/page.resy") - 117) < 0.2
    graph.activate()
    for ext in (("pdf", "tif", "png") if name == "FIG3" else ("pdf", "tif")):
        raster = (f" tr1.Unit:=2 tr1.Width:={WIDTH_PX[name]} tr2.{ext.upper()}.dotsperinch:=300"
                  if ext != "pdf" else "")
        op.lt_exec(f'expGraph -sw type:={ext} filename:="{name}" path:="{OUT}"'
                   f' overwrite:=replace tr.Margin:=2{raster};')
        assert (OUT / (name + "." + ext)).stat().st_size > 1000
    print(name, "verified data, plots, saved labels and exports", file=log)


if __name__ == "__main__":
    with (ROOT / "figure.log").open("w", encoding="utf-8", buffering=1) as log:
        try:
            assert os.getpid() != 43212
            OUT.mkdir(exist_ok=True)
            op.set_show(False)
            for name in WIDTH_PX:
                repair(name, log)
            print("PASS", file=log)
        except Exception:
            traceback.print_exc(file=log)
    op.lt_exec("doc -s; def timerproc {exit;}; timer 1;")
