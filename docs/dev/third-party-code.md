# Integrate third-party code

GWASLab is licensed under GPL-3.0-only. Code from another project may enter the repository
in only two ways:

1. **Port under a compatible licence.** The upstream licence lets GPL-3.0-only code include
   it, and the port keeps the upstream notices.
2. **Clean-room rewrite.** A new implementation written from published papers and user
   documentation, without anyone on the implementation side reading the upstream source.

There is no third option. Code under an incompatible licence or with no licence is not copied,
translated, adapted, or used as a line-by-line reference, even in part, even for constants or
a single function.

## What counts as integration

The rule applies to any code that ships in this repository or in a GWASLab distribution,
whatever the language, including:

- copying or vendoring files or functions;
- translating source to Python or NumPy, such as a C++, R, or Fortran routine;
- adapting code structure, control flow, or hard-coded constants read from the upstream source;
- code an agent or a person wrote while reading the upstream source.

Calling a separately installed program or R package from a wrapper does not bring its code
into GWASLab. List the tool and its licence in
[External programs and R packages](../LICENSE.md#external-programs-and-r-packages), and do not
bundle its binaries or source.

## Check the licence

Read the licence file in the upstream repository at the exact version or commit you port, and
the licence declared in its package metadata. When they disagree or are missing, treat the
code as unlicensed.

| Upstream licence | Port allowed |
| --- | --- |
| MIT/Expat, BSD-2-Clause, BSD-3-Clause, ISC, zlib, public domain or CC0 | Yes |
| Apache-2.0 | Yes |
| LGPL-2.1-or-later, LGPL-3.0 | Yes |
| GPL-2.0-or-later, GPL-3.0-only, GPL-3.0-or-later | Yes |
| MPL-2.0, unless marked "Incompatible With Secondary Licenses" | Yes |
| GPL-2.0-only, LGPL-2.1-only | No: clean-room rewrite |
| No licence file, "all rights reserved", or a licence statement only on a website | No: clean-room rewrite |
| Academic-only, non-commercial (such as CC BY-NC), no-modification, or no-redistribution terms | No: clean-room rewrite |
| AGPL, SSPL, a custom licence, or anything not listed here | Ask the maintainer before writing code |

A paper's publication licence covers its text, not the authors' software. A method described
in a paper can always be implemented from the paper.

## Port compatible code

1. Record the upstream project, version or commit, files ported, and licence.
2. Keep the upstream copyright and licence notice in the ported module, and credit the
   authors in the module docstring.
3. Add the project to `NOTICE` and to [Code shipped with GWASLab](../LICENSE.md#code-shipped-with-gwaslab).
   Include the licence text in `NOTICE` when the upstream licence requires it, as Apache-2.0
   and BSD do.
4. Verify the port against the upstream tool's output on a small fixture, as described in
   [Verify a calculation](maintain-gwaslab.md#verify-a-calculation).

## Write a clean-room rewrite

A clean-room rewrite separates the people or agents who may read the upstream source from
those who write the GWASLab code.

1. **Write the specification.** Describe the method in `development/cleanroom/<tool>/SPEC.md`
   from papers, supplementary material, manuals, and published documentation only. Cite each
   source. Do not read or quote the upstream source, and do not copy constants from it; derive
   them or cite where the documentation states them.
2. **Write the interface.** State in `development/cleanroom/<tool>/INTERFACE.md` the function
   names, inputs, outputs, and GWASLab conventions the caller needs, without saying how the
   method is computed.
3. **Implement from those two files.** The implementer, a person or a fresh agent session,
   works from `SPEC.md`, `INTERFACE.md`, and the cited papers. The implementer must not read
   the upstream source, an earlier port of it in this repository, or its git history,
   including GWASLab v4.
4. **Test against the official tool as a black box.** Compare outputs from the released
   upstream binary or package on shared fixtures. Running the tool is allowed; reading its
   source is not.
5. **Record provenance.** Keep the `development/cleanroom/<tool>/` folder with the sources
   consulted, who or which session wrote the specification and the implementation, and the
   test comparison. Credit the method's authors and cite their papers in the module docstring
   and [references](../PaperReference.md). Do not add the upstream project to `NOTICE`, because
   no upstream code is included.

A rewrite that changes the results of an existing public op needs maintainer confirmation, as
described in [Verify a calculation](maintain-gwaslab.md#verify-a-calculation).

## Review checklist

Before merging a change that adds or touches third-party code, check that:

- the upstream licence and version are recorded and appear in the table above as allowed, or
  the change is a documented clean-room rewrite;
- `NOTICE`, [License](../LICENSE.md), and the module docstring credit the upstream project for
  a port;
- a clean-room folder exists for a rewrite and the implementation cites only its specification
  and papers.
