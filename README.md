Radio data of TDEs

A description is available at https://arxiv.org/abs/2603.06056

---

## k_CR calculator for radio TDEs

A single-file Python tool that selects the correct closure relation for the
circumnuclear-medium (CNM) density index `k_CR` and evaluates it from the
temporal index `α` and the electron spectral index `p`.

It implements every row of Tables 2-5 of the accompanying paper
([arXiv:2603.06056](https://arxiv.org/abs/2603.06056)): relativistic jets in
the coasting and Blandford-McKee (BM) phases, and non-relativistic outflows
in the coasting, Sedov-Taylor (ST) and deep-Newtonian (DN) phases.

Convention: `Fν ∝ t^(-α) ν^(-β)` and `n(R) ∝ R^(-k)`.

### Requirements

Python 3.8 or newer. Only the standard library is used.

### Usage

Interactive (Chinese by default, `-e` for English):

```bash
python3 kcr_calculator.py
python3 kcr_calculator.py -e
```

The script asks for `α`, `p`, the outflow type, the cooling regime, the
frequency ordering and the dynamical phase, then prints the selected table
row, the formula and `k_CR`.

Non-interactive:

```bash
python3 kcr_calculator.py -a -1.16 -p 2.28 --jetted --cooling slow --order amc --phase bm
python3 kcr_calculator.py -a 2.55 -p 3.04 --nonrel --order amc --phase coasting
python3 kcr_calculator.py -a 2.55 -p 3.04 --nonrel --order mac --phase dn
python3 kcr_calculator.py -p 3.04 --k 2.0
python3 kcr_calculator.py -p 3.04 --k 2.0 --nonrel --order mac --phase dn
python3 kcr_calculator.py --beta -2 --k 2.0
python3 kcr_calculator.py --beta 1.02 --k 2.0 --nonrel --order mac --phase st
```

An uncertainty may be appended as `+-` (or `-+`), e.g. `-a -1.16+-0.02`.
It is propagated to `k_CR` and to every value in the comparison table.
Use `--json` for machine-readable output.

### Options

| Option | Meaning |
| --- | --- |
| `-a, --alpha` | temporal index `α` (uncertainty optional) |
| `-p, --p` | electron spectral index `p` (uncertainty optional) |
| `-k, --k` | CNM density index `k`; when given, `α` is computed forward from `p` and `k` |
| `-b, --beta` | spectral index `β`; when given, `α` is looked up from the row's β label and computed from `β` and `k` |
| `--jetted` / `--nonrel` | outflow type: `β = -2` or `β = (p-1)/2` |
| `--cooling {fast,slow}` | jetted only: `νa<νc<νm` or slow cooling |
| `--order {acm,amc,mac}` | frequency ordering |
| `--phase {coasting,bm,st,dn,both}` | dynamical phase (`dn`/`both` require `--order mac` for non-relativistic outflows) |
| `-e, --english` | English output (default: Chinese) |
| `--json` | JSON output |

### Library use

The module has no import side effects, so it can be imported from another
script (add its directory to `sys.path`):

```python
import sys; sys.path.insert(0, "RadioTDEs")
import kcr_calculator as kc

res = kc.evaluate(2.55, 3.04, "nonrel", "ST", ordering="MAC")   # α -> k
print(res.k, res.k_err, res.path)
print(kc.report(res, show_candidates=False))                    # returns a str

al = kc.alpha_from_k(3.04, 2.0, "nonrel", ordering="MAC", phase="DN")  # p,k -> α
print(al.alpha, al.k_back)

br = kc.beta_alpha_rows(-2.0, 2.0)      # β,k -> α (list of matching rows)
print(br[0].row.segment, br[0].alpha)

print(kc.ROWS[0].alpha_of_beta(-2.0, 2.0))   # the table's α(β) column

kc.set_language("en")   # global output language (default: zh)
```

`evaluate` / `alpha_from_k` raise `ValueError` on invalid combinations
(e.g. deep-Newtonian with `νa<νm<νc`); `report*` only returns strings;
`selftest(verbose=False)` / `verify_paper(verbose=False)` only return bool.
The public names are listed in the module's `__all__`.

### Self-checks

```bash
python3 kcr_calculator.py --selftest      # inverts alpha(k) back to k for every row
python3 kcr_calculator.py --verify-paper  # reproduces the 26 k_CR values of Table 6
python3 kcr_calculator.py --list-tables   # prints all formulas of Tables 2-5
```

### Notes

- `β` is set by the outflow type: `β = -2` for jetted TDEs (low-frequency,
  self-absorbed plateau) and `β = (p-1)/2` for non-relativistic outflows.
- For jetted TDEs in slow cooling, the coasting rows carry no `k_CR`
  (`α = -2` independent of `k`); the script reports this instead of a number.
- Table 5 (deep-Newtonian) only exists for `νm<νa<νc` and has two branches,
  `2 < p < 3` and `p >~ 3`. With any other ordering (`νa<νm<νc` in particular)
  there is no DN closure relation, and the script rejects `--phase dn`/`both`
  instead of silently reusing the `νm<νa<νc` rows.
- `coasting` is available for any `α`; for non-relativistic outflows, `α < 1`
  only makes it the default choice.
- The calculation can also be run forward: with `--k` and `-p`, the script
  evaluates `α(k, p)` of the selected row (or, without an outflow type, of
  every row of Tables 2-5). Add `-a` as well to print the measured `α`
  against the prediction (in table mode the closest row is marked).
  Interactive mode still runs `α → k`; use the CLI for the forward direction.
- A third direction accepts `β` directly together with `k`
  (`--beta ... --k ...`). It uses the `α(β)` column of Tables 2-5, i.e.
  `α` as a function of `β` and `k` only. Rows are matched by their β label:
  `β = p/2` gives `p = 2β`, `β = (p-1)/2` gives `p = 2β+1` (these `p` values
  only select the `2 < p < 3` / `p >~ 3` branch of Table 5), while `-2`,
  `-1/3`, `1/2`, `-5/2` are matched as constants (fractions such as `-1/3`
  are accepted). Optional `--jetted/--nonrel`, `--cooling`, `--order`,
  `--phase` only filter which rows are listed; because one β can belong to
  several segments/phases, every match gets its own `α`. The first two rows
  of the `p >~ 3` branch of Table 5 keep an explicit `p` in `α(β)`, so they
  read `—` until `-p` is supplied.

### Reference

If you use this script, please cite [arXiv:2603.06056](https://arxiv.org/abs/2603.06056).
