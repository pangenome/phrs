# Tracker against the REAL review (`PEER_REVIEW.md`)

Extracted from the Nature editor's letter + five referee reports. **Statuses are TODO**: this file
is a skeleton so that the mapping is done against the actual referees rather than against the
simulated critique in `paper_prep/synthesis/SIMULATED_PEER_REVIEW_v1.md`.

Status key: `answered` / `partial` / `not addressed` / `disputed` / `n/a`.

## Structure of the real review

| line | block |
|---|---|
| 1 | michelle.trenkmann@nature.com |
| 59 | Referee #1: evolutionary genomics, recombination |
| 61 | Referee #3: genome organization |
| 63 | Referee #5: human genomics |
| 66 | Referees' comments: |
| 68 | Referee #1 (Remarks to the Author): |
| 101 | Referee #1 (Remarks on code availability): |
| 106 | Referee #2 (Remarks to the Author): |
| 110 | Referee #2 (Remarks on code availability): |
| 115 | Referee #3 (Remarks to the Author): |
| 145 | Referee #4 (Remarks to the Author): |
| 150 | Referee #5 (Remarks to the Author): |
| 167 | Referee #5 (Remarks on code availability): |

## Referee points

### Referee #1: evolutionary genomics, recombination (line 59)

- [ ] point 1 — status: TODO
- [ ] point 2 — status: TODO

### Referee #3: genome organization (line 61)

- [ ] point 1 — status: TODO
- [ ] point 2 — status: TODO

### Referee #5: human genomics (line 63)

- [ ] point 1 — status: TODO
- [ ] point 2 — status: TODO

### Referees' comments: (line 66)

- [ ] status: TODO

### Referee #1 (Remarks to the Author): (line 68)

- [ ] status: TODO

### Referee #1 (Remarks on code availability): (line 101)

- [ ] status: TODO

### Referee #2 (Remarks to the Author): (line 106)

- [ ] status: TODO

### Referee #2 (Remarks on code availability): (line 110)

- [ ] status: TODO

### Referee #3 (Remarks to the Author): (line 115)

- [ ] status: TODO

### Referee #4 (Remarks to the Author): (line 145)

- [ ] status: TODO

### Referee #5 (Remarks to the Author): (line 150)

- [ ] status: TODO

### Referee #5 (Remarks on code availability): (line 167)

- [ ] status: TODO

## Cross-check before sending anything

`python3 scripts/ci/audit_response_numbers.py` computes the numbers of six groups (F_ST, module
architecture, clade support, arm type, mouse Mantel, v1.3.2 record count) from their source tables
and checks the phrases that quote them in the paper and the letter. Run it after any edit here.
