"""Add manuscript notes, native connector anchors and Arial math runs to the editable slide.

FIG. 1 is a workflow diagram with no computed data. FIG1.scene.json describes every box, arrow and label;
a scene renderer turns it into scene.pptx (not kept), and this script turns scene.pptx into FIG1.pptx.
"""
from copy import deepcopy
from pathlib import Path
import re
from pptx import Presentation
from pptx.enum.text import MSO_AUTO_SIZE
from pptx.oxml.xmlchemy import OxmlElement
from pptx.oxml.ns import qn

here = Path(__file__).parent
prs = Presentation(here / "scene.pptx")
slide = prs.slides[0]
def fix_text_frames(shapes):
    for shape in shapes:
        if hasattr(shape,"shapes"):
            fix_text_frames(shape.shapes)
        elif shape.has_text_frame and shape.text:
            shape.text_frame.auto_size=MSO_AUTO_SIZE.NONE
            shape.text_frame._txBody.bodyPr.set("anchorCtr","0")
fix_text_frames(slide.shapes)
ids = {}
for prop in slide._element.xpath(".//p:cNvPr"):
    key = prop.get("descr", "")
    if key.startswith("sci-ppt:"):
        ids[key[8:]] = prop.get("id")

# OOXML site indices for rectangles and diamonds: top, left, bottom, right.
anchors = {
    "to-validation": ("in-frame", 3, "valid-frame", 1),
    "reject-input": ("valid-frame", 3, "halt-frame", 1),
    "accept-input": ("valid-frame", 2, "drive-frame", 0),
    "drive-to-solver": ("drive-frame", 2, "solve-frame", 0),
    "solver-to-gate": ("solve-frame", 2, "gate-frame", 0),
    "escalate": ("gate-frame", 3, "mp-frame", 1),
    "keep-stage-3": ("gate-frame", 2, None, 0),
    "return-high-precision": ("mp-frame", 2, None, 0),
    "report-results": ("checks-frame", 3, "out-frame", 1),
}
for cx in slide._element.xpath(".//p:cxnSp"):
    key = cx.xpath("./p:nvCxnSpPr/p:cNvPr")[0].get("descr","")[8:]
    if key not in anchors:
        continue
    start, i, end, j = anchors[key]
    nv = cx.xpath("./p:nvCxnSpPr/p:cNvCxnSpPr")[0]
    for tag, target, index in [("stCxn",start,i),("endCxn",end,j)]:
        if target:
            el=OxmlElement("a:"+tag)
            el.set("id",ids[target])
            el.set("idx",str(index))
            nv.append(el)

# Arial lacks several Unicode superscripts. Set PowerPoint's editable baseline property.
for run in list(slide._element.xpath(".//a:r")):
    value = run.find(qn("a:t")).text or ""
    if not re.search("[ₛ⁻⁰¹⁶]", value):
        continue
    parent=run.getparent()
    for part in re.split("([ₛ]+|[⁻⁰¹⁶]+)",value):
        if not part:
            continue
        child=deepcopy(run)
        span=child.find(qn("a:rPr"))
        if part=="ₛ" or part[0] in "⁻⁰¹⁶":
            span.set("baseline","-23000" if part=="ₛ" else "30000")
            # Keep raised and lowered glyphs above 8 pt after print export.
            span.set("sz","1410")
            part=part.translate(str.maketrans("ₛ⁻⁰¹⁶","s−016"))
        child.find(qn("a:t")).text=part
        run.addprevious(child)
    parent.remove(run)

for span in slide._element.xpath(".//a:rPr[@sz]"):
    if int(span.get("sz"))<820:
        span.set("sz","820")
notes=slide.notes_slide.notes_text_frame
notes.text=(here/"notes.txt").read_text()
prs.core_properties.title="KinSTEP steady-state calculation"
prs.core_properties.subject="JCP manuscript workflow, new Figure 1"
prs.save(here/"FIG1.pptx")
