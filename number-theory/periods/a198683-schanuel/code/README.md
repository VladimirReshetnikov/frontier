# Computing and comparing principal tower values

[Study guide](../README.md) · [Paper and command list](../paper/a198683.pdf) · [Recorded runs](../logs/README.md)

Run the commands at the end of the paper from this directory. The supplied environment used `python-flint` 0.9.0 and `mpmath`. The [ProveIt](https://github.com/VladimirReshetnikov/ProveIt) comparison and export scripts take the external `Combinatorics/ExpressionEnumeration/PowerTowers/Research/A198683/data` directory as `CORPUS_DATA`.

- [Exact arithmetic](schanuel_a198683.py) is the starting point through 12 and supports the one-unknown calculation at 13. [Direct checks through 12](direct_check.py) and [the check at 13](direct_check13.py) evaluate representatives independently. [Certification](certify.py), [comparison](compare2.py) and [export](export.py) connect to the corpus and [class tables](../data/README.md).
- [Parametric arithmetic](param_engine.py) tracks unknown branch integers. [run16.py](run16.py) takes a target level, [run17.py](run17.py) is a companion driver and [export_v2.py](export_v2.py) produces the [extended tables](../data/v2/README.md). [uncond.py](uncond.py) combines value and log-modulus tests. [numcheck.py](numcheck.py) tests consistency of merges.
- At 15 see [branch identifications](lev15.py), [real-part bounds](rex2.py), [their driver](rex2_run.py) and [precision estimates](a15_bit.py).

At 18, building the keys alone used about 7.6 GB in the supplied run. The certification step exceeded available memory.
