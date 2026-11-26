# Structure/activity entry linking

This package links structure entries to activity entries. See decisions D4,
D6, and D9 in [`../../../docs/decisions.md`](../../../docs/decisions.md).

## Rule

A structure entry and an activity entry are linked **only if both** of these exist:

- a molecule link between the structure entry's molecule and the activity
  entry's molecule, and
- a target link between the structure entry's target and the activity entry's
  target.

## Planned approach

1. Join structure entries to molecule links, then to activity entries that
   share a linked molecule.
2. Keep only pairs whose targets have a target link.
3. Store each entry link with its molecule link type, target link evidence
   (best identity, number of linked sequences), and whether the linked
   structure chains are close to the ligand.

## Validation

PDBbind pairs serve as ground truth. Each run reports how many PDBbind pairs
are recovered, broken down by molecule link type and target identity, so the
effect of threshold changes can be compared.

`service.py` is a placeholder and does not generate links yet.
