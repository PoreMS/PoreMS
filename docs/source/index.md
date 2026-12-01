---
hide-toc: true
---

# PoreMS

:::{figure} /images/pore.svg
:align: center
:width: 60%
:::

```{include} ../../README.md
:start-after: <!-- start elevator-pitch -->
:end-before: <!-- end elevator-pitch -->
```

To see the code, report a bug or contribute, please visit the
[GitHub repository](https://github.com/PoreMS/PoreMS). A browser-based
interface is available with the [PoreMS App](https://github.com/PoreMS/PoreMS-App),
a step-by-step wizard for configuring the pore geometry, attaching surface
molecules and downloading a GROMACS-ready structure without writing Python
scripts.

## Tutorials

1. [Generate molecules](molecule.md) to attach to the pore surface.
2. [Generate a pore](pore.md) and functionalise its surface.
3. Combine several [shapes](shape_examples.md) into one pore system.
4. Follow an exemplary [workflow](workflow.md) from the pore to a molecular
   dynamics simulation with [GROMACS](https://www.gromacs.org/).

The [API reference](api.rst) documents every module in full.

## Installation

```{include} ../../README.md
:start-after: <!-- start installation -->
:end-before: <!-- end installation -->
```

:::{toctree}
:hidden:

molecule
pore
shape_examples
workflow
:::

:::{toctree}
:hidden:
:caption: API

api
:::
