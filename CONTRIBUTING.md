# Contributing to Analytic Number Theory Exponent Database

Contributions to the ANTEDB are very welcome!  For short contributions (such as correcting a typo, or adding a reference or citation), one can simply email the correction to one of the maintainers of the ANTEDB ([Terence Tao](mailto:tao@math.ucla.edu), [Timothy Trudgian](mailto:timothy.trudgian@unsw.edu.au), or [Andrew Yang](mailto:andrew.yang1@unsw.edu.au)).  Alternatively, if one has familiarity with Github, one can submit a [Github Pull Request](https://github.com/teorth/expdb/pulls) (PR) to the [Github repository](https://github.com/teorth/expdb) with the suggested changes, or raise a [Github issue](https://github.com/teorth/expdb/issues).

Some specific information about types of contributions:

## Contributing a new reference to the blueprint

The references are stored at [references.bib](https://github.com/teorth/expdb/blob/main/blueprint/src/references.bib) in BibTeX format.  If possible, please try to maintain the alphabetical ordering of the references by first order.

## Contributing to a chapter of the blueprint

The chapters are stored in [this directory](https://github.com/teorth/expdb/tree/main/blueprint/src/chapter).  One can use standard LaTeX commands in these chapters.  One can also use the \uses{} macro to indicate which results depend on which other ones, for the purpose of filling out the dependency graph, though at the current stage of the project we are not making heavy use of this feature.

It is fine to suggest incomplete contributions, for instance stating a result with only a very sketchy proof or reference.  For an extremely incomplete contribution (e.g., a vague statement of a result without a reference, or proposing a new direction for the ANTEDB without contributing significant content), consider opening up a Github issue instead of a pull request.

If you propose to add a new chapter, or rearrange existing ones, one will also have to modify [content.tex](https://github.com/teorth/expdb/blob/main/blueprint/src/content.tex).  It is also recommended that each chapter be labeled, in order for the blueprint to be able to assign a stable name to the web page for that chapter.  It is recommended to see if [print.tex](https://github.com/teorth/expdb/blob/main/blueprint/src/print.tex) compiles before submitting the pull request. [Note: some LaTeX compilers may have difficulty with some of the packages.  `xelatex` generally works well though.]

Some examples of possible chapter topics to contribute can be found in the [introduction to the ANTEDB blueprint](https://teorth.github.io/expdb/blueprint/intro-chapter.html).  Please feel free to contact [Terence Tao](https://www.math.ucla.edu/~tao/) if you are interested in fleshing out one of these chapters, in order to coordinate with any other contributors.

For standalone chapter submissions that are not integrated with the rest of the blueprint, add the `\unintegrated` macro at the beginning of the chapter.  We will eventually plan to integrate the content more fully in to the ANTEDB, but are happy to take unintegrated submissions as a first step towards that.

## Contributing to Python code

Python code is stored in [this directory](https://github.com/teorth/expdb/tree/main/blueprint/src/python).  References to python code within the blueprint can be made using the (somewhat crude) `\code{}`, `\python{}`, `\literature{}`, and `\derived{}` macros, defined in [common.tex](https://github.com/teorth/expdb/blob/main/blueprint/src/macros/common.tex).

## Contributing to Lean code

Lean code is stored in [this directory](https://github.com/teorth/expdb/tree/main/Expdb).  A formalization effort is underway, but at present it covers only a small portion of the blueprint (the basic notation, $L^2$ integral estimate, exponential sum growth exponent, and exponent pair chapters); contributions extending it to further chapters are very welcome.  If you would like to work on a substantial piece of formalization, please do not hesitate to discuss it with the maintainers of the ANTEDB first, or raise a suitable [issue on the Github repository](https://github.com/teorth/expdb/issues), in order to coordinate with any other contributors.

When a blueprint result is formalized, annotate its statement in the blueprint with the `\lean{}` macro, listing the names of the corresponding Lean declarations, together with the `\leanok` macro.  Every declaration named in a `\lean{}` macro must also be listed in [lean_declarations.txt](https://github.com/teorth/expdb/blob/main/scripts/lean_declarations.txt), which is checked against the compiled Lean code by continuous integration; a renamed declaration therefore has to be updated in all three places.

Where a blueprint convention already has a standard Mathlib representation, please use that representation rather than introducing a new one.  Lean docstrings should refer to blueprint results by their label (for instance `beta-def`) rather than by their number, as the numbering is liable to change.

Every Lean file begins with the following copyright header, placed before the `module` line; individual contributions are recorded in the Git history.

```lean
/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
```

## A note on notational conventions

The ANTEDB is intended to collect results on analytic number theory exponents in the literature in such a way that they can be combined as readily as possible, by either humans or computers.  Because of this, we have made efforts to select standardized notations to apply globally across the ANTEDB, and to express results from the literature in these standardized notations, even if they are expressed in a somewhat different notation in the original source material.

For instance, we have chosen to use a "cheap nonstandard analysis" convention for asymptotic notation, as it efficiently hides the "epsilons and deltas" in the exponents, which has some technical advantages for the numerical side of the project as it often allows exponents to be represented by rational numbers which can be easily manipulated by exact arithmetic rather than floating point arithmetic.

The focus on the ANTEDB is on the exponent bounds in the literature, rather than the notational choices from that literature, and the addition of notational conventions to the ANTEDB that duplicate ones that are already present in the database is therefore discouraged in order to maximize interoperability of results.  However, it is conceivable that there is a case for globally refactoring the ANTEDB to switch from a current notational convention to new one; if so, one should set up a [Github issue](https://github.com/teorth/expdb/issues) to discuss the pros and cons of such a global switch.

## Creating a similar database

If you wish to create a database similar to the ANTEDB, but with a different scope, you may wish to set up a Lean Project with a Blueprint by following [these instructions](https://github.com/pitmonticone/LeanProject).  (The ANTEDB only formalizes a small portion of its blueprint in Lean; nevertheless, the Blueprint-based structure of a Lean project is quite convenient for such a database, even for the portions that have no accompanying Lean code.)

If you do create a new mathematical database, consider registering it at [Mathbases](https://github.com/MathBases/MathBases).
