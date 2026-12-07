"""Run a vendored script (unmodified copy) with the vendored package on sys.path.
Usage: python3 -I -B run_vendor.py [--pkg DIR] SCRIPT ARGS...
--pkg picks the package folder: vendor (unmodified 0.3.0, the default) or vendor_srsfix
(0.3.0 with the shortest-RS fix of the 27 Oct amendment)."""
import os, runpy, sys
here = os.path.dirname(os.path.abspath(__file__))
pkg = "vendor"
if sys.argv[1] == "--pkg":
    pkg = sys.argv[2]
    sys.argv = sys.argv[:1] + sys.argv[3:]
sys.path.insert(0, os.path.join(here, pkg))
script = sys.argv[1]
sys.argv = sys.argv[1:]
runpy.run_path(script, run_name="__main__")
