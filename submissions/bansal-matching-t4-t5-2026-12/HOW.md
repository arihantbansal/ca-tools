Construction: Bush index-one orthogonal array with erased symbols and a bipartite matching of missing interactions to erased cells.

Built from: N/A

Program: `python3 programs/matching.py --emit T K V` prints a matching array. It needs only Python 3.10 or later. The command for each array is in claims.csv. There are no random seeds.

AI tools used: yes

## Matching arrays

Use q = k - 1 and d = q - v, and compute in GF(q). For extension fields encode
elements by base-p digits with the constant coefficient least significant. The
moduli at q = 16, 25, 27 are X^4 + X + 1, X^2 + 2 and X^3 + 2X + 1.

The starting rows are the polynomials of degree below t, evaluated at every
field element, followed by the coefficient of X^(t-1). Labels 0 to d - 1 are
erased. The program deletes a structured set of polynomials of low degree, then
assigns every interaction that lost its only witness to a different erased cell
in a surviving row. One matching works for every interaction up to scaling, so it
is computed once per field. Unmatched erased cells become the first kept symbol.

Run `python3 programs/matching.py` with no arguments to check that every matching is
complete.

## Checks

Every file here was read back and passed `ca_verify` version 2 from ca-tools at
full strength, over all column sets.

## Attribution

The starting arrays are K. A. Bush's orthogonal arrays of index unity. Related
work includes symbol fusion by Colbourn, Kéri, Rivas Soriano and Schlage-Puchta. The matching
extends the method of `bansal-matching-2026-12`. No existing array file was used.
Arihant Bansal directed the project. GPT-6.3 Astra in OpenAI Codex developed the
constructions.
