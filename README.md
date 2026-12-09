# Certificates for Large $\ell$-Rank in Class Groups of Imaginary Quadratic Fields

This repo addresses Epoch FrontierMath Open Problems problem titled [Large $\ell$-Rank in Class Groups of Imaginary Quadratic Fields](https://epoch.ai/frontiermath/open-problems/class-group-rank). It asks for a general algorithm, but tests it on the following 31 pairs $(\ell, r)$:

The challenge set is 

$$\begin{align*}
    \ell = 3 & \quad r = 9, 10, 11, 12, 13, 14, 15, 16 \\
    \ell = 5 & \quad r = 6, 7, 8, 9, 10, 11, 12 \\
    \ell = 7 & \quad r = 5, 6, 7, 8, 9, 10 \\
    \ell = 11 & \quad r = 4, 5, 6, 7, 8 \\
    \ell = 13 & \quad r = 4, 5, 6, 7, 8
\end{align*}$$

All of these cases were open at the time of posting the problem. This repo currently contains a certificate for 
- $(11, 4)$ [Dec 8, 2026]



## Certificate format

Per the Epoch submission format, each line of [`certificates.txt`](certificates.txt) names an imaginary quadratic field $\mathbb{Q}(\sqrt{-D})$ and gives $r$ independent ideal classes of order $\ell$ in it. That proves the class group of the field has $\ell$-rank at least $r$. 

More precisely, each certificate is one line of the form

$$
\ell \,|\, r \,|\, D \,|\, a_1,b_1,c_1 \,|\, \cdots \,|\, a_r,b_r,c_r
$$

- $\ell$ is the prime and $r$ is the rank being certified.
- $D$ is a positive integer such that $-D$ is a fundamental discriminant. The field is $K = \mathbb{Q}(\sqrt{-D})$.
- Each triple $a_i, b_i, c_i$ is the binary quadratic form $a_i x^2 + b_i xy + c_i y^2$ with $a_i > 0$ and $b_i^2 - 4a_ic_i = -D$. It represents one ideal class of $K$, and composing forms multiplies classes.

The line claims that each of the $r$ classes has order exactly $\ell$ and that they are independent, so together they generate a subgroup $(\mathbb{Z}/\ell\mathbb{Z})^r$ of the class group $\operatorname{Cl}(K)$. For example, Epoch's sample line for the pair $(3, 3)$ is

```text
3|3|4447704|390,-96,2857|921,-786,1375|346,-68,3217
```

which gives three independent classes of order $3$ in $\mathbb{Q}(\sqrt{-4447704})$.

## Check it yourself

```sh
python3 verifier.py certificates.txt
```

This needs only Python 3.8 or later, with no other software or packages. It prints one line per certificate:

```text
PASS (11, 4)  discriminant -108747291834817861389738629283147145026191047  subgroup order 14641
```

## Adding a certificate

1. Append its line to `certificates.txt`. Keep the file free of comments and blank lines so that it can be submitted as it stands.
2. Run `python3 verifier.py certificates.txt`. Every line must print `PASS`. If the verifier reports that it cannot factor $D$, add a line `D p1 p2 ...` with the prime factors of $D$ to a file `factorizations.txt` next to `certificates.txt`. The verifier checks those numbers and does not trust them.
3. Put the pair in the list above, and add a file `notes/ℓ-r.md` that says where the field came from and who found it.
