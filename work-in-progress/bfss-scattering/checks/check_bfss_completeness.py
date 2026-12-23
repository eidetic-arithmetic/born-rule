"""Finite checks for detecting a refined escape and the BFSS references."""
from itertools import combinations
from pathlib import Path
import re

import numpy as np


def check_separation(rng):
    # Distinct vector velocities with weighted means. The diameter of a
    # refined cluster at fixed mean is exactly its extra quadratic speed.
    ntests = 0
    for n in range(2, 13):
        for k in range(2, n+1):
            sizes = np.diff([0, *sorted(rng.choice(np.arange(1, n), k-1, replace=False)), n])
            c = rng.normal(size=(k, 9))
            c -= np.average(c, axis=0, weights=sizes)
            gap = min(np.linalg.norm(c[i]-c[j]) for i, j in combinations(range(k), 2))
            Y = []
            for count in sizes:
                y = rng.normal(size=(count, 9))
                Y.append(y-y.mean(axis=0))
            Y = np.vstack(Y)
            Y *= gap/(100*max(1., np.linalg.norm(Y)))
            p = np.repeat(c, sizes, axis=0) + Y
            np.testing.assert_allclose(p.sum(axis=0), np.zeros(9), atol=1.e-14)
            np.testing.assert_allclose(np.linalg.norm(p)**2,
                                       sizes @ (c*c).sum(axis=1)+np.linalg.norm(Y)**2)
            # A regrouping mixing two clusters has squared error at least
            # half their mixed pair squared distance.
            assert (.98 * gap)**2 / 2 > np.linalg.norm(Y)**2
            ntests += 1
    return ntests


def slug(heading):
    return re.sub(r"[^\w\s-]", "", heading.lower()).replace(" ", "-")


def check_links():
    root = Path(__file__).resolve().parent.parent
    pages = list(root.glob("BFSS-*.md"))
    sections = {page.name: {slug(title) for title in re.findall(
        r"^#+ (.*)$", page.read_text(), flags=re.M)} for page in pages}
    n = 0
    for page in [root/"README.md", *pages]:
        for name, anchor in re.findall(r"\]\((BFSS-[^#)]+\.md)(?:#([^)]+))?\)",
                                       page.read_text()):
            assert name in sections, (page.name, name)
            assert not anchor or anchor in sections[name], (page.name, name, anchor)
            n += 1
    return n


if __name__ == "__main__":
    print("Regrouping and kinetic energy tests", check_separation(np.random.default_rng(118)))
    print("Local BFSS references", check_links())
