# DIRAC-NEO Species Basis Shell Archive

Copyright (C) 2026 Eric Brown

## Scope

The NEO checkpoint records the basis used by each particle species as shell-major
exponents and contraction coefficients. The AIM export keeps its existing
unrolled electronic primitive tables and adds a separate descriptive archive
for the source Gaussian shells. This archive does not change the exported
orbital coefficients or density.

AIM HDF5 v1.0 defines `contracted_shells` below electronic basis sectors and
also permits that group below each populated `/multicomponent/species_<k>`.
DIRAC-NEO currently exports its existing electron primitives and does not emit
the complete AIM multicomponent species records needed to use the latter
location. To keep this basis-only archive distinct from a complete
Non-BO Quantum Species state, its producer extension group is:

```text
/basis/neo_species_shell_archive
```

It contains `n_species`, `n_shell_records`, `n_primitives`,
`species_center_index[n_species]`, `species_mass_me[n_species]`,
`species_charge[n_species]`, and the following shell arrays:

| Dataset | Shape | Meaning |
| --- | --- | --- |
| `species_index` | `[n_shell_records]` | Zero-based species index for each shell |
| `center_index` | `[n_shell_records]` | Zero-based molecular center |
| `angular_momentum` | `[n_shell_records]` | Shell angular momentum `l` |
| `is_cartesian` | `[n_shell_records]` | `1` Cartesian, `0` spherical |
| `group_index` | `[n_shell_records]` | Zero-based archive shell identity; native shell identity is retained and offset per species to avoid collisions |
| `coefficients_are_normalized` | `[n_shell_records]` | `1`; primitive normalization is in the coefficients |
| `primitive_offsets` | `[n_shell_records + 1]` | Zero-based shell-major offsets |
| `exponents` | `[n_primitives]` | Gaussian exponents in bohr⁻² |
| `contraction_coefficients` | `[n_primitives]` | Normalized primitive contraction coefficients |

`species_index=0` identifies electrons; quantum nuclei follow in the order of
the `.QUANTUM` input records. `species_center_index` is `-1` for the electron
species and is a zero-based center for a quantum nucleus. `species_center_index`
is metadata for the species center; each `center_index` remains the actual
molecular center of an individual basis shell.

## WFX representation

The same archive is represented by one optional top-level block:

```text
<AIM NEO Species Basis Shell Archive>
 <Species Count>
  n_species
 </Species Count>
 <Species Records>
  species_index center_index mass_me charge
  ...
 </Species Records>
 <Shell Record Count>
  n_shell_records
 </Shell Record Count>
 <Primitive Count>
  n_primitives
 </Primitive Count>
 <Shell Records>
  species_index center_index angular_momentum is_cartesian group_index coefficients_are_normalized n_prim
  ...
 </Shell Records>
 <Primitive Offsets>
  ...
 </Primitive Offsets>
 <Primitive Exponents>
  ...
 </Primitive Exponents>
 <Contraction Coefficients>
  ...
 </Contraction Coefficients>
</AIM NEO Species Basis Shell Archive>
```

Species indices and group indices are zero-based. WFX shell and nuclear species
center indices are one-based; `0` in a species record denotes the electron
species, whose HDF5 center is `-1`. The flat primitive arrays are concatenated
in shell-record order. Every record is one contraction vector; repeated
`group_index` values are reserved for multiple contractions of the same native
shell and require matching center, `l`, Cartesian/spherical form, normalization
flag, primitive count, and exponents.

## Native source and normalization

The electron shell identity comes from the `shell` column emitted by DIRAC's
`interface_ao` writer. The interface writes one coefficient vector per shell
and states that normalization is absorbed in the contraction coefficients.
Each `.SHELL` input line defines one quantum-nucleus shell, with a distinct
identity. The electron coefficients are copied from `interface_ao`; quantum
nucleus coefficients are the explicit `CINTgto_norm(l, exponent)` values used
by the NEO libcint basis. Therefore each archive record marks
`coefficients_are_normalized=1`. The electron Cartesian/spherical flag is
copied from `interface_ao/is_spherical`; quantum-nucleus shell form follows
`.CARTNUC`.

The native checkpoint still carries its existing `shell_species`,
`shell_centers`, `shell_angular`, `shell_nprim`, `exponents`, and `contractions`
datasets unchanged. It adds `shell_group`, `shell_cartesian`, and
`shell_coefficients_are_normalized` so the archive identity and convention are
explicit rather than inferred during export.

## AIM parser support

This is a DIRAC-NEO producer extension, not part of AIM HDF5 v1.0 or
AIM-WFX-3.0. The central AIM HDF5 and WFX readers/writers still need support
for `/basis/neo_species_shell_archive` and the top-level
`AIM NEO Species Basis Shell Archive` block before AIM can load or round-trip
these records. Existing required unrolled primitive data remains authoritative.
