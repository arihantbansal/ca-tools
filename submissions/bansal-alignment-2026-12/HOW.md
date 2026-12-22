Construction: Two-dimensional row-space alignment of two CPHF blocks by independent column scalings, following Jack Yuan's construction of [CA(1449; 6, 13, 3)](https://coveringarraytools.org/ca/1449/6/13/3/).

Built from: Christopher Smolen's CPHF_2_13_5_5.txt and Bai XunDi's CPHF_2_15_8_6_8bf794b5.txt and CPHF_2_19_11_6.txt at [ca-tools revision a57cc94](https://github.com/chrispbsmolen/ca-tools/tree/a57cc9492dfbb2cac80ea9dd699a2d3e98f3923e/table).

Program: The deterministic recipe below reproduces the files. The scales are supplied, so no search or random seed is needed.

AI tools used: yes

Arihant Bansal directed this work. OpenAI Codex developed and checked the constructions.

Ignore header lines beginning with `#`. Read each data line of the indicated seed file as a matrix with one column per integer. Write each integer as t base-q digits, most significant first, padding on the left with zeroes. Keep the first matrix and multiply each column of the second matrix by the corresponding scale in GF(q).

For every choice of t columns at least one of the two restricted matrices has rank t. Thus its row space alone covers every word there. Both matrices have rank t and the stacked rank is 2t−2. Their row spaces overlap in exactly q² points, leaving 2qᵗ−q² rows in the union.

For sections 1 and 3, take the set union of the two row spaces, sort the distinct rows in numeric lexicographic order and write decimal symbols from 0 to q−1 with single spaces and a final LF on every row. Equivalently, row-reduce each generator matrix to reduced echelon form, traverse the coefficient tuples in lexicographic order and merge the two sorted streams, emitting ties once.

## 1. Five symbols, strength 5, 13 columns

Use `table/certificates/CPHF_2_13_5_5.txt` from Smolen's restricted-pairs submission. The scales are

    1 2 1 2 1 2 2 4 2 4 2 4 2

This gives 6,225 rows. Among 1,287 column sets, 198 have full rank only in the first block, 204 only in the second and 885 in both.

## 2. Eight symbols, strength 6, 15 columns

Use `table/cphf_families/CPHF_2_15_8_6_8bf794b5.txt` from Bai XunDi's Singer family. Use the binary polynomial basis modulo x³+x+1, with the least significant bit giving the constant coefficient. The scales are

    1 3 6 3 2 2 2 1 7 3 6 7 5 5 6

Begin each new row basis with the following two vectors, in order.

    1 2 2 7 5 5 7 3 3 1 4 7 7 6 3
    2 7 0 6 0 3 0 1 2 1 1 5 4 1 7

Scan the corresponding scaled matrix's rows from top to bottom, appending each row that increases rank. Divide every column of each basis by its first entry in GF(8). Encode columns again in base 8. Both first rows now consist of ones and the second rows agree. Use the affine pairs 2 expansion, which gives 524,224 rows. The full-rank counts are 404, 404 and 4,197 respectively.

## 3. Eleven symbols, strength 6, 19 columns

Use `table/certificates/CPHF_2_19_11_6.txt` from Bai XunDi's Singer construction. The scales are

    7 1 8 1 7 3 4 6 2 5 1 3 5 9 2 5 5 9 4

This gives 3,543,001 rows. The full-rank counts are 1,949, 1,949 and 23,234 respectively.
