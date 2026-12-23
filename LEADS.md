# Choosing the leads

This page says how leads are chosen from everything the [searches](LOOP.md) found. There is no fixed number: every polymer that passes becomes a lead.

> **Status:** the rule is fixed. No candidate has been ranked with it yet.

The rule was written after the search results were known. About 40 example structures had been seen while checking those results, but none had been ranked. The bar in step 3 was set using measured polymers only.

## The rule

Start with every dependable hit from all 18 searches and from plain screening, whichever method found it. Then keep only those that pass each step:

1. **Not already measured.**
2. **Both models agree.** The steering model and the judge each predict a Tg of at least 200 °C, and each learned from a polymer with a similarity of at least 0.3.
3. **At least an 80% chance of a real Tg of 200 °C or more**, estimated by a third model trained on all 7,101 measured polymers.
4. **New:** not in PI1M.
5. **One per group.** Of polymers with a similarity of 0.6 or more, only the one with the best chance stays.
6. **Can plausibly be made**, checked by hand as described below. At most 40 are checked, best chance first.

### Why 80%

Measured polymers were held back from the model, which then estimated their chances. These are the ones given at least 80%, among polymers about as unfamiliar as the generated ones (similarity of 0.3 to 0.6):

| Held back | Given at least 80% | Really 200 °C or more |
|---|---|---|
| Random polymers | 132 | 119 (90%) |
| New ring systems | 769 | 737 (96%) |
| New polymer families | 1,051 | 997 (95%) |

Two limits:

- Few of these are hydrogen-rich. Of those with at least 8% hydrogen, the three tests gave 6, 1 and 1 polymers a chance of 80% or more. All of them passed, but that is a very small sample.
- The searches looked for high predictions, so they favour polymers the models overestimate. The real success rate for leads will probably be lower than in the table.

### The check by hand

A polymer passes only if all four answers are yes:

1. **Link:** is there a known reaction that forms the bonds joining its repeat units?
2. **Monomers:** are the monomers known, or a few ordinary steps from known compounds?
3. **Clean:** is it free of groups that would interfere with that reaction or react in use, such as a free amine or phenol?
4. **Room:** does it avoid bonds between rings that are blocked on both sides, which are hard to form in long chains?

Each answer and the reason for it will be listed. This is a judgement from published chemistry, not proof that the polymer can be made.

## Running it

```bash
uv run python -m polyshield.leads bar         # the table above
uv run python -m polyshield.leads shortlist   # steps 1 to 5
```
