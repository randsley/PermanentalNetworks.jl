# Would cycle covers help to clear invoices?

**No, not on this evidence.** In 750,000 Romanian invoices, almost everything that can be settled
without cash is two firms cancelling mutual debts. Longer cycles add at most 2.6 % of the invoice
value, so there is little for a network method to do. Checked on 29 December 2026.

This was a feasibility check, not a preregistered experiment. It decided whether to write a
protocol for one.

## The question

Firms that owe each other in a ring can cancel the smallest of the debts without cash. `Zλ` sums
over sets of disjoint cycles, so it might say which firms such clearing depends on when some
invoices fail. That needs a network with enough to settle, little lost by allowing each firm only
one cycle, and components small enough for exact permanents.

## Data

P. Esteva de la Rosa (2026), Mendeley Data V1,
[doi:10.17632/28rbmvwsm9.1](https://doi.org/10.17632/28rbmvwsm9.1), CC BY 4.0; source given there:
IMI, Ministry of Economics, Romania. It has 751,192 invoices from January 2012 to 8 February 2024,
with debtor, creditor, amount, issue date and due date. The records are pseudonymised but not guaranteed
anonymous. They are not in this repository, no attempt was made to identify anyone, and only totals
per window are kept (`results/windows.csv`).

## Method

Sixty windows: the invoices issued within 7, 30 or 90 days of 1 February, May, August and November,
2019–2023. In each, invoices between the same two firms in the same direction are added up. Then:

* **Can be settled:** the largest circulation, by linear programming. Debts can be split.
* **One cycle per firm:** the most that disjoint cycles settle, as in `Zλ`, where a cycle settles its
  length times its smallest debt. Bounded from both sides by assignment problems.
* **Two firms:** the part that mutual debts cancel, with no network involved.

## Result

Values are pooled over the 20 windows of each length.

| Issued within | Can be settled, of all value | Kept with one cycle per firm | Two firms, of what can be settled | Longer cycles add, of all value |
|:--|--:|--:|--:|--:|
| 7 days | 11.0 % | 87–88 % | 99.1 % | 0.1 % |
| 30 days | 41.5 % | 70–82 % | 95.8 % | 1.7 % |
| 90 days | 45.6 % | 63–79 % | 94.4 % | 2.6 % |

Three marks were set before the data were seen: at least 5 % of value can be settled; one cycle per
firm keeps at least 35 % of it; at least 30 components have 5 to 20 firms. All three were passed (the
lowest share kept in any window was 38 %). They did not separate two-firm offsetting, which was looked
at only afterwards. It settles the question: beyond it, the gain is below the 5 % mark.

There is also little to study. Of the 320 components of 5 to 20 firms in the 90-day windows, 48 have any
cycle longer than two firms, and 24 have several. The windows overlap, so these are not all different.

## Limits

* One source, whose authors say that it is not shown to be representative of Romania
  ([arXiv:2608.23060](https://arxiv.org/abs/2608.23060)).
* Invoices are grouped by issue date, not by what was still unpaid, and there is no record of payment
  or dispute.
* Obligations only. Slovenia's national system gains much of its clearing from finance firms that link
  long chains ([arXiv:2605.02436](https://arxiv.org/abs/2605.02436)); such links are not tested here.

## What would reopen it

Data in which longer cycles settle a real share of the value, and a record of which obligations
failed. The method to beat would then be the linear program solved again over a sample of failures.

## Files

```
julia --project=experiments experiments/clearing/test/runtests.jl
julia --project=experiments -t 4 experiments/clearing/invoices.jl <file.csv.gz>    # under a minute
```

| File | Contents |
|:--|:--|
| `settle.jl` | components, largest circulation, bounds for one cycle per firm |
| `invoices.jl` | reads the published file (checked by SHA-256) and writes the totals |
| `test/runtests.jl` | known answers, and the bounds against enumeration |
