# Changelog of the `isospec` crate

The crate's own versions; the C++ library it bundles has its own
(`isospec::LIBRARY_VERSION`), carried as semver build metadata after the `+`
(`0.2.0+2.6.3`: crate 0.2.0, IsoSpec 2.6.3) and listed with each release.

## 0.2.0+2.6.3 (unreleased)

Bundles IsoSpec 2.6.3. Breaking before 1.0 only in that `Envelope::from_threshold`,
`from_total_prob` and `binned` are now generic over `IsoArg`: an argument that
reached `&Iso` by deref coercion (`&Box<Iso>`, `&Arc<Iso>`) needs an explicit
`&*`.

- Envelopes from an `Iso` given by value: `Envelope::from_threshold`,
  `from_total_prob` and `binned` take `&Iso` or `Iso` (the new sealed trait
  `IsoArg`), and `Iso::into_envelope()` returns an `OwnedEnvelopeBuilder`. An
  owned `Iso` is moved into the computation instead of copied, which saves
  0.5-0.7 us per call for a 30-residue peptide (4.6 to 3.9 us binned at 1 Da).
- Intel Macs (`x86_64-apple-darwin`) are no longer tested in CI and not
  supported; the crate may still build there.
- `Envelope::confs_flat()`: all configurations as one borrowed `&[i32]`
  (a row of counts per peak), for array libraries; `Envelope::isotope_numbers()`
  gives the split of a row by element.

## 0.1.0+2.6.0 (2026-10-26)

First release, bundling IsoSpec 2.6.0.

- Molecules (`Iso`) from formulas, peptide sequences with Unimod
  modifications, FASTA sequences, compositions or raw isotope data.
- Envelopes: threshold, total probability, stochastic and binned; arithmetic,
  statistics and Wasserstein distances.
- Generators: threshold, layered, ordered and stochastic, as iterators or
  step by step with configurations.
- The element table, compositions and Unimod tables.
