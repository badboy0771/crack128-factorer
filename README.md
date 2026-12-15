# crack128-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/badboy0771/crack128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/badboy0771/crack128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors batches of up to 128 integers below 2^62 into primes, as fast as
pure Python allows. One gcd against the primorial of the primes below
1000 strips every small factor; deterministic Miller-Rabin (proven
small base sets below their thresholds, the seven bases that decide
every integer below 2^64 above them) separates primes from composites;
composites fall to a staged Pollard p-1 / Pollard-Brent rho search with
unrolled inner loops and batched gcds, so the hardest semiprimes are
often cracked by a C-level modular exponentiation instead of tens of
thousands of Python-level rho steps. Square and cube roots are checked
exactly, repeated inputs are cached, and the program is fully
deterministic.

## Run it

```sh
python3 main.py < sample.txt
```

With the grader's `/input/<id>.in` present it reads that file and
writes `/output/<id>.out`; otherwise it reads stdin and writes stdout.

---

<sub>Entered on [make.fun](https://make.fun/?ref=k699ajzx&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
