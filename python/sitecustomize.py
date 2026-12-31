"""
Apply sndswRootCompat when ROOT is imported.

Python runs sitecustomize from PYTHONPATH at startup
import hook, so ROOT is not loaded unless the script itself imports it.
"""
import importlib.abc
import importlib.util
import sys


class _SndswRootCompatHook(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path=None, target=None):
        if name != "ROOT":
            return None
        sys.meta_path.remove(self)
        spec = importlib.util.find_spec("ROOT")
        if spec is None or spec.loader is None:
            return spec
        exec_module = spec.loader.exec_module

        def exec_then_patch(module):
            exec_module(module)
            try:
                import sndswRootCompat
            except Exception as err: `import ROOT`
                print(f"sndswRootCompat not applied: {err}", file=sys.stderr)

        spec.loader.exec_module = exec_then_patch
        return spec


sys.meta_path.insert(0, _SndswRootCompatHook())
