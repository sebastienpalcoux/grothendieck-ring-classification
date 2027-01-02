# Rank seven · Reproducing the revised proof

Sébastien Palcoux · *Grothendieck rings of complex fusion categories: rank 7*

The revised proof classifies **33 based rings**. Their order, fusion tensors and sharp bounds agree with [Hexagon v3](https://hexagonmath.org/2612.01766v3). The classification uses Frobenius divisibility and independent realizations. The [changes and citation guide](CHANGES.md) explains where the arguments differ. The [concordance](concordance.tsv) gives both sets of numbers and pages.

The [33 multiplication tables](baseline/realized_rings.json) have the same SHA-256 digest as the series catalogue. Row numbers run from 1 to 33. Basis labels within a row run from 0 to 6, with 0 the unit. The entry `N[i][j][k]` is the coefficient of the simple object labelled `k` in the ordered product of `i` and `j`.

## Run the calculations

Extract the reproduction ZIP. Run these commands in the directory containing this guide. The first group needs only Python 3.10 or later, the standard library and assertions enabled. All programs run offline.

~~~sh
sha256sum -c --quiet SHA256SUMS
python3 -BES verify.py --jobs 3 --verbose
~~~

The [driver](verify.py) verifies the 49 original file digests in [baseline](baseline/SHA256SUMS) and runs 33 tasks. It calls the new [programs](checks/), selected archived routines and the spider calculation. The full record is in [manuscript.txt](records/manuscript.txt). For one group, append `--only` and a group name from the table. The option is repeatable.

| Group | Calculation |
|---|---|
| `integral` | Integral dimension lists, center restrictions, strict weak integrality and group models |
| `upper` | High-degree field and conductor tests |
| `cubic` | Signed descent, units and cubic survivors |
| `quartic` | Field, descent, interval and large-height calculations |
| `quadratic` | Paired codegrees, repeated records, the last codegree and the end of the search |
| `inventory` | Catalogue, multiplication tables, models, lower ranks and divisibility on all simple labels |

For a short check of the answer and the companion identifications, run the following commands. The second uses saved GAP products.

~~~sh
python3 -BES verify.py --only inventory --verbose
python3 -BES run.py --only inventory --verbose
~~~

## Additional checks

The [second driver](run.py) runs 30 tasks in [auditchecks](auditchecks/). Some recalculate an enumeration in a different way, some enlarge the search and some compare with the same witnesses or finite lists. The drivers share inputs, so the task counts overlap.

~~~sh
python3 -BES run.py --jobs 4 --gap --sanitize --verbose
~~~

The [recorded run](records/audit.txt) used CPython 3.14.4, a C++17 compiler supporting signed 128-bit integers, undefined-behavior sanitization and fresh GAP character products with SmallGrp. Omit `--gap` to use [the saved products](records/groups.dat). Omit `--sanitize` to retain integer trapping alone. The default compiler is `g++`. The option `--no-cxx` gives a partial run that omits the six quartic interval faces. Lower the job count to reduce memory usage. The order and timings vary.

Select individual groups with `--only inventory`, `integral`, `upper`, `cubic`, `quartic`, `descent`, `quadratic` or `single`. Add `--logs PATH` to save separate transcripts. In particular, [quartic_static.py](auditchecks/quartic_static.py) checks the static and Fourier estimates with rational arithmetic, [geometry.cpp](auditchecks/geometry.cpp) covers the interval domains and [partners.py](auditchecks/partners.py) compares the realizations with the tensors and center data.

The [inventory check](auditchecks/inventory.py) reads the two [printed tables](inputs/printed-tables.tex) directly. It checks all 33 dimensions, multiplicities and identifiers and the 99 printed moments. In the repository it also matches both excerpts to the complete TeX. In an isolated archive, place a copy of the manuscript named `rank7-v4.tex` beside this guide to perform the same comparison.

Regenerate the [six quadratic planes](records/planes.tsv) and the [231 global, adjoint and local quotient tests](records/quotients.tsv) as follows.

~~~sh
python3 -BES checks/planes.py --tsv > planes-new.tsv
python3 -BES checks/local.py --tsv > quotients-new.tsv
cmp records/planes.tsv planes-new.tsv
cmp records/quotients.tsv quotients-new.tsv
~~~

For the historical calculations alone, use the command below. The [record](records/baseline.txt) contains 30 tasks, including calculations superseded in this revision. The documentation and numbering in [baseline](baseline/) are historical.

~~~sh
(cd baseline && python3 -BES replay.py --jobs 3 --verbose)
~~~

## Scope and sources

The code checks finite assertions under the reductions proved in the paper. The existence of the categories, the descent arguments and the cited theorems remain mathematical inputs. The proof uses no rank-eight classification result. A full human verification of the revised proof is pending.

- Sébastien Palcoux's [previous paper](https://hexagonmath.org/2612.01766v3) is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [pinned series](https://github.com/sebastienpalcoux/grothendieck-ring-classification/tree/304f04f6e7c2c1071755376e9f62802caae6c91e/manuscripts/revised) supplies the unchanged baseline, the rank-five and rank-six input catalogues and the [spider program](companions/spider/spider.py) from its rank-seven reproduction ZIP.
- Sebastian Burciu, Sébastien Palcoux and Ce Shen, [Frobenius divisibility for fusion categories and their module categories](https://hexagonmath.org/2612.01644v4). [Ce Shen’s Lean project](https://github.com/shencebebetterme/FrobeniusDivisibility/blob/f5c46d34e294cb97c82d3e4ba534defc249f2cbd/formalization.yaml) covers Theorem 1.1 and the Hopf algebra specialization. It is separate from the proof and programs for rank seven.
- Sébastien Palcoux, [Noncommutative Grothendieck rings of complex fusion categories: rank 7](https://hexagonmath.org/2612.01122v1). The [companion sources](https://github.com/sebastienpalcoux/grothendieck-ring-classification/tree/552cfaf78b7529f456b0158127eea942f0ec348c/manuscripts/rank7/noncommutative) supply the three fusion tensors and [the six matrices from Appendix A](companions/noncommutative/appendix-a.tex).
- Huixuan He, Zhengwei Liu and Sebastien Palcoux, [The Morita class of the Fibonacci Hecke category of type A₃](https://hexagonmath.org/2612.01445v2). The two [data files](companions/morita/) from the [Morita certificates](https://github.com/sebastienpalcoux/morita-fib-hecke-a3/tree/main/certificates) are byte-identical to the corresponding files in the noncommutative companion. The computation here checks the use of those data in rank seven.
- GPT-6.3 Astra assisted with the original research and manuscript. OpenAI Codex assisted with this revision and its verification programs. The [change log](CHANGES.md) identifies the main changes.
