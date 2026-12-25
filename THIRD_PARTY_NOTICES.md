# Third-party notices

The root MIT licence applies to original software and associated software documentation in this repository to the
extent that Anthony Monnerot holds the rights to license them, unless otherwise noted. Third-party material keeps its
own terms.

## 1. Odrzywołek's SymbolicRegressionPackage (MIT)

Source: https://github.com/VA00/SymbolicRegressionPackage, revision c3d890ee844146b48bf951261ac5a3fc8a51bfae.

- `lean/EmlStarMirrors.lean`: the definitions listed at the top of the file are adapted from
  `EML/Complex/Semantics.lean` and `EML/Basic.lean`. The same notice is reproduced in the file.
- `branch_safety_final.py`: its arithmetic blocks (`exp`, `ln`, `zero`, `neg`, `sub`, `add`, `inv`, `mul`) are,
  symbol by symbol, those of `EML_toolkit/EML_compiler/eml_compiler_v4.py` at that revision. Other scripts of this
  repository define similar blocks; they were not included in this comparison. A file of the same name is archived at
  https://doi.org/10.5281/zenodo.19183008; it was not compared.

```text
The MIT License (MIT)

Copyright (c) 2016 VA00

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## 2. The source paper (CC BY 4.0)

`reference/Odrzywolek_2603.21852v2.pdf`: A. Odrzywołek, *All elementary functions from a single operator*,
https://arxiv.org/abs/2603.21852v2, distributed by its author under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). It is **not** covered by the MIT licence
of this repository.
