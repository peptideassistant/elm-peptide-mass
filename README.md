# Peptide mass

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence.

```
elm install peptideassistant/elm-peptide-mass
```

```elm
import PeptideMass exposing (plain)

oxytocin =
    PeptideMass.fromString { plain | amide = True, disulfides = 1 } "CYIQNCPLG"

Result.map PeptideMass.formula oxytocin           -- Ok "C43H66N12O12S2"
Result.map PeptideMass.averageMass oxytocin       -- Ok 1007.193
Result.map PeptideMass.monoisotopicMass oxytocin  -- Ok 1006.43646
Result.map (PeptideMass.mz 2) oxytocin            -- Ok (Just 504.2255)
```

## Limits

- Only the 20 standard amino acids. Anything else returns an error.
- The only changes to the chain are an acetylated N-terminus, a C-terminal amide and disulfide bonds within the peptide.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). The same library is available for [other languages](https://peptideassistant.com/go/peptidemass). MIT license.
