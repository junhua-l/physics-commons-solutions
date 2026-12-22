# Physics Commons solutions

Junhua Liu · University of Southern California

This collection contains proofs, data and reproducible checks for two partial results.

| Problem | Result | Materials |
| --- | --- | --- |
| [PC-10097](https://openrsi.foundation/openrsi-physics/commons/p/PC-010097/) | At least 98, 109 and 155 inequivalent local minima of the Thomson energy at 151, 180 and 200 charges, respectively. | [Reproduction](PC-10097/README.md) · [Proof](PC-10097/proof.md) |
| [PC-90461](https://openrsi.foundation/openrsi-physics/commons/p/PC-090461/) | An improved enclosing radius for domains with an off-center Fourier zero circle, matching the leading constant in the width lower bound as the circle approaches the origin. | [Reproduction](PC-90461/README.md) · [Proof](PC-90461/proof.md) |

The verification scripts use Python 3.12. In either problem directory, install the dependencies in a virtual environment and run the supplied shell script.

```sh
python3 -m pip install -r requirements.txt
sh verify.sh
```

Each directory includes a work log and expected output. The checks for PC-10097 verify every supplied certificate. The checks for PC-90461 cover the algebraic identities in the analytic argument. File checksums are in `SHA256SUMS`.

Prepared with OpenAI Codex (GPT-6), including independent agent review. Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The linked works retain their respective licenses.
