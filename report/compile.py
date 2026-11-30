r"""Compile report/report.typ and onepager/onepager.typ with Typst (run with the shared
_tools venv python). Prints full diagnostics on failure. Usage, from the repo root:
    ..\_tools\.venv\Scripts\python report\compile.py [report|onepager]
"""
import sys

import typst

TARGETS = {"report": ("report/report.typ", "report/qchem-vqe-report.pdf"),
           "onepager": ("onepager/onepager.typ", "onepager/qchem-vqe-onepager.pdf")}
for name in sys.argv[1:] or TARGETS:
    src, pdf = TARGETS[name]
    try:
        typst.compile(src, output=pdf, root="..")
        print("compiled", pdf)
    except typst.TypstError as e:
        print(e.diagnostic.encode("ascii", "replace").decode())
        sys.exit(1)
