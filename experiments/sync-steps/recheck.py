from reference import real
from core import ledger, np

for s in "ABC":
    Z = ledger(s + ".Gcheck")["G"]
    assert np.array_equal(Z, real(s, "G"))
    print("Recomputed all G counts", s, Z[0].sum())
