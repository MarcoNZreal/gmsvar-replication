"""Load the published DYNOTEARS implementation (causalnex 0.12.2, structure/dynotears.py) without importing the
package's PyTorch modules: the files are loaded unmodified, only causalnex/structure/__init__.py is bypassed."""
import sys, types, importlib.util, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "causalnex")
def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); mod = importlib.util.module_from_spec(spec); sys.modules[name] = mod; spec.loader.exec_module(mod); return mod
pkg = types.ModuleType("causalnex"); pkg.__path__ = [ROOT]; sys.modules["causalnex"] = pkg
st = types.ModuleType("causalnex.structure"); st.__path__ = [os.path.join(ROOT, "structure")]; sys.modules["causalnex.structure"] = st
sm = _load("causalnex.structure.structuremodel", os.path.join(ROOT, "structure", "structuremodel.py")); st.StructureModel = sm.StructureModel
_load("causalnex.structure.transformers", os.path.join(ROOT, "structure", "transformers.py"))
dyn = _load("causalnex.structure.dynotears", os.path.join(ROOT, "structure", "dynotears.py"))
from_numpy_dynamic = dyn.from_numpy_dynamic
