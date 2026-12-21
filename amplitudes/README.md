# Disk amplitudes

This directory contains the connected disk amplitudes of three and four closed strings on the D3-brane at order (α′)²
that were computed for the paper, on explicit external states, together with the value of the action on the same
states.

```
amplitudes/
  index.csv              one row per record: channel, role, value, value of the action, provenance
  channels.tsv           number of records per channel and split
  3_fields/<fields>.npz  momenta and polarisations of every set of three external states, with the disk value
  4_fields/<fields>.npz  the same for four external states
```

## Files and channels

A file is named by its external fields, in the order C0, C2, C4, h, phi, B: for example `3_fields/C2C2phi.npz` holds
the amplitudes of two R-R two-forms and a dilaton, and `4_fields/C0hBB.npz` those of an axion, a graviton and two
NS-NS two-forms. The four-field files cover all 61 assignments of four fields with R-R fields.

Each `.npz` file contains, for its N sets of states with n legs,

| array | shape | content |
|---|---|---|
| `wave_sha256` | (N,) | SHA-256 of `'\|'.join(species)`, the bytes of `k`, and the bytes of the n polarisations |
| `species` | (N,) | leg species joined by `\|`, from `C0`, `C2`, `F5`, `h`, `phi`, `B` (`F5` stands for C4) |
| `k` | (N, n, 10) complex | momenta |
| `pol_data`, `pol_offsets` | (M,), (N, n+1) | leg j of state i is `pol_data[pol_offsets[i, j]:pol_offsets[i, j+1]]` |
| `disk` | (N,) complex | direct disk amplitude (NaN if the states carry only a neutral transfer) |
| `neutral_transfer` | (N,) complex | neutral-transfer target (NaN if none) |

The order of the legs is given by `species`; it is the order of the momenta and polarisations. A polarisation has one
component for C0 and φ, 100 components (a 10×10 matrix, row-major) for h, B and C2, and 252 for the five-form.

```python
import numpy as np
d = np.load("amplitudes/3_fields/C2C2phi.npz")
i = 0
species = str(d["species"][i]).split("|")                       # ['C2', 'C2', 'phi']
k = d["k"][i]                                                   # (3, 10)
off = d["pol_offsets"][i]
legs = [d["pol_data"][off[j]:off[j + 1]] for j in range(3)]
eps_C2_a = legs[0].reshape(10, 10)
A = d["disk"][i]
```

A **neutral transfer** is not a worldsheet amplitude of its own channel: it is the R-R amplitude obtained from NS-NS
amplitudes and the lower-order vertices through the S-duality of the neutral sector. It is stored separately from the
direct disk amplitudes.

## Conventions

- **Momenta.** Ten-dimensional, contravariant, all incoming, metric mostly plus, tangent directions 0–3 and normal
  directions 4–9; plane waves e^{ik·x}. Every k is null and the tangent momenta sum to zero. Some four-field sets have
  complex momenta (points on contours around poles).
- **Polarisations.** Lower indices. `h` is the Einstein-frame metric perturbation δg_E (the paper writes
  g_E = η − 2h, so its h is −δg_E/2); `phi` is the dilaton with unit polarisation; `B` and `C2` are the potentials,
  with F_3 = dC_2 − C_0 H and leading WZ coupling −P[C_2]∧𝓕.
- **Five-form.** The 252 lexicographically sorted lower components of the full self-dual field strength, electric and
  magnetic parts together, supplied once, with F_5 = ⋆F_5, (⋆F)_{M1…M5} = (1/5!) ε_{M1…M5}^{N1…N5} F_{N1…N5} and
  ε_{0…9} = +1. In the three-field sets F_5 = k♭ ∧ C_4; in the four-field sets the array includes the Fourier factor,
  F_5 = i k♭ ∧ C_4.
- **Normalisation.** Values are in the units of the action of the top-level README: the amplitude of
  ∫ d⁴σ √−γ Σ_j c_j e^{m_j φ} O_j on the given waves, linear in each polarisation, without the momentum-conserving
  δ-function along the brane. In the normalisation of the worldsheet computation the disk amplitude is −1/64 times
  this value.
- **Orientation.** √−γ ε_T^{0123} = ε_N^{456789} = +1 for the orientation in which the leading WZ term is
  +T_D3 ∫ P[C_4].
- **Connected amplitude.** The values are the full connected amplitude at order (α′)²: contact terms and all exchanges
  of bulk fields, photons and displacements of the lower-order action.

## The index

`index.csv` has one row per record. The main columns are:

| column | content |
|---|---|
| `record_id`, `n_fields`, `channel` | identifier, number of external fields, file name |
| `species`, `file`, `row`, `wave_sha256` | the external states and where they are stored |
| `kind` | `direct` (worldsheet amplitude) or `neutral_transfer` |
| `role`, `split` | the role of the record in the paper (below) |
| `value_re`, `value_im` | the amplitude |
| `precision`, `value_hp_re`, `value_hp_im`, `stored_re`, `stored_im` | extended-precision value where available (below) |
| `prediction_re`, `prediction_im`, `residual` | the value of the action on the same states, where stored, and \|A[S] − A_disk\| / max(1, \|A[S]\|, \|A_disk\|) |
| `source_channel`, `inventory`, `source`, `source_sha256`, `hp_source`, `prediction_source` | provenance labels |

`split` groups the records as in the paper:

- `fit`: used to determine coefficients;
- `heldout`: reserved before the coefficients were determined;
- `pole_or_control`: points on contours around poles, Ward-identity samples and controls;
- `other`: further amplitudes (archived values, transfers to other channels).

The same set of states can carry several records, for example a direct amplitude and a neutral transfer, or the same
amplitude computed twice. Each `.npz` row is one set of states and carries one value per kind; in `index.csv`,
`canonical` is `yes` for the record that supplies it and names that record otherwise. Where an extended-precision
evaluation exists (`precision` = `dirac128`), that value is the canonical one, with its digits in `value_hp_re`,
`value_hp_im`, and the double-precision value of the record is kept in `stored_re`, `stored_im`.

`source_channel` is the label under which a record was produced, with the codes `1` = C0 (F_1), `3` = C2 (F_3),
`5` = C4 (F_5), `h` = graviton, `p` = dilaton, `B` = NS-NS two-form (e.g. `hB35`, `1111`), and for three fields also
`FF`, `FH`, `HF` = φC2C2, φC2B, φBC2 and `axFF`, `axHH`, `axFH`, `axHF` = C0 with C2C2, BB, C2B, BC2. The species of
every record is given explicitly in `species`. The remaining provenance columns identify the record in the archives
of the computation, which are not part of this repository.

The stored four-field predictions were evaluated with the action in a form that writes the couplings ∇φ F_3 ∇F_3 of
`string_frame/dbi_three_fields:1`–`7` with more contractions; all other couplings are those of
`string_frame/action.json`.

## Not included

- Two closed strings: these amplitudes are the closed-form result of Garousi and Myers, re-evaluated in the paper.
- Three-field targets derived from identities rather than computed on the worldsheet.
