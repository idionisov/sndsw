"""
Keep sndsw's Python scripts working with ROOT >= 6.40.

Applied automatically at ``import ROOT`` by ``sitecustomize.py``
Imported explicitly by shipRoot_conf.
Two PyROOT changes are undone:

1. Updated ROOT 6.40 to use the older memory-management policy. Previously, both Python
   and C++ were trying to delete the same objects, causing crashes at startup or exit.
   This workaround should be removed in ROOT 6.44 and updated to explicitly assign
   ownership using ROOT.SetOwnership(obj, False).

2. Attribute access to directory contents. ROOT 6.42 removed ``f.cbmsim``;
   only ``f["cbmsim"]`` / ``f.Get("cbmsim")`` remain. sndsw uses the attribute
   form widely, so restore it as a fallback for names that are not attributes.

3. Overload resolution. ROOT 6.42 passes a Python int to the ``Float_t``
   overload of the detectors' ``SetConfPar`` instead of the ``Int_t`` one, so
   every integer geometry parameter (numbers of walls, planes, bars...) reads
   back as 0 through GetConfParI and the detectors are built empty. Route ints
   (not bools-as-flags or floats) to ``SetConfPar(TString, Int_t)`` again.
"""
import warnings

import ROOT


def _apply():
    if hasattr(ROOT, "SetHeuristicMemoryPolicy"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FutureWarning)
            ROOT.SetHeuristicMemoryPolicy(True)

    tdir = ROOT.TDirectory
    if "__getattr__" not in tdir.__dict__:
        def __getattr__(self, name):
            if name.startswith("__") and name.endswith("__"):
                raise AttributeError(name)
            obj = self.Get(name)
            if not obj:
                raise AttributeError(
                    f"'{type(self).__name__}' object has no attribute '{name}'")
            return obj

        tdir.__getattr__ = __getattr__


# Detector classes with SetConfPar(TString, Int_t) next to a Float_t overload.
_CONF_PAR_CLASSES = ["Scifi", "MuFilter", "EmulsionDet", "DriftTube", "Floor"]


@ROOT.pythonization(_CONF_PAR_CLASSES)
def _pythonize_set_conf_par(klass, name):
    generic = klass.SetConfPar
    try:
        as_int = generic.__overload__("TString,Int_t")
    except (LookupError, TypeError):
        return

    def SetConfPar(self, key, value):
        if isinstance(value, int):  # bool is an int too: stored as 0/1
            return as_int(self, key, int(value))
        return generic(self, key, value)

    SetConfPar.__doc__ = generic.__doc__
    klass.SetConfPar = SetConfPar


_apply()
