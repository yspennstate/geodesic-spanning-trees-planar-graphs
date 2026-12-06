import cutlib
from collections import Counter
good = []
for R in (9, 10):
    for holes in (0.0, 0.08):
        for seed in range(400):
            cutlib.NOX = True
            a = cutlib.run(R, holes, seed, "random", n0=3, N=5)
            if not a.startswith("ESCAPE"):
                continue
            cutlib.NOX = False
            b = cutlib.run(R, holes, seed, "random", n0=3, N=5)
            if b == "ok":
                s = cutlib.STATE
                good.append((R, holes, seed, len(s["W"]), s["ncomp"], len(s["cut"] - s["rayverts"])))
print(len(good))
for g in good[:25]:
    print(g)
