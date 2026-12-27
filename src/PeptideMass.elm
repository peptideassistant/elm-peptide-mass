module PeptideMass exposing
    ( Peptide, Options, plain, fromString, Error(..), errorToString
    , sequence, formula, averageMass, monoisotopicMass, mz
    )

{-| Works out the formula, average mass, monoisotopic mass and m/z of a linear
peptide from its one-letter sequence.

Only the 20 standard amino acids are read. The mass is for the peptide itself:
salts such as acetate or trifluoroacetate, and any water, are not included.


# Reading a sequence

@docs Peptide, Options, plain, fromString, Error, errorToString


# Results

@docs sequence, formula, averageMass, monoisotopicMass, mz

-}


type alias Atoms =
    { c : Int, h : Int, n : Int, o : Int, s : Int }


{-| A peptide read from its one-letter sequence.
-}
type Peptide
    = Peptide String Atoms


{-| Changes to the plain chain: an acetylated N-terminus, a C-terminal amide,
and the number of disulfide bonds within the peptide.
-}
type alias Options =
    { acetyl : Bool, amide : Bool, disulfides : Int }


{-| No changes to the chain.

    { plain | amide = True }

-}
plain : Options
plain =
    { acetyl = False, amide = False, disulfides = 0 }


{-| Why a sequence could not be read. `InvalidDisulfides` means the number of
bonds is negative, or there are fewer than two cysteines for each.
-}
type Error
    = Empty
    | UnknownAminoAcid Char
    | InvalidDisulfides


{-| A short description of the error.
-}
errorToString : Error -> String
errorToString error =
    case error of
        Empty ->
            "sequence is empty"

        UnknownAminoAcid letter ->
            "unknown amino acid " ++ String.fromChar letter

        InvalidDisulfides ->
            "each disulfide bond needs two cysteines"


{-| Read a one-letter sequence. Case and spaces are ignored.

    fromString { plain | amide = True, disulfides = 1 } "CYIQNCPLG"
        |> Result.map formula
    --> Ok "C43H66N12O12S2"

-}
fromString : Options -> String -> Result Error Peptide
fromString options text =
    let
        letters =
            String.words text |> String.concat |> String.map upper

        cysteines =
            String.length (String.filter ((==) 'C') letters)
    in
    if String.isEmpty letters then
        Err Empty

    else
        String.foldl (\letter -> Result.andThen (addResidue letter)) (Ok water) letters
            |> Result.andThen
                (\atoms ->
                    if options.disulfides < 0 || options.disulfides * 2 > cysteines then
                        Err InvalidDisulfides

                    else
                        -- each bond removes two H
                        { atoms | h = atoms.h - 2 * options.disulfides }
                            |> addIf options.acetyl acetylGroup
                            |> addIf options.amide amideGroup
                            |> Peptide letters
                            |> Ok
                )


{-| The sequence in capitals, without spaces.
-}
sequence : Peptide -> String
sequence (Peptide letters _) =
    letters


{-| The molecular formula, such as `C43H66N12O12S2`.
-}
formula : Peptide -> String
formula (Peptide _ atoms) =
    [ ( "C", atoms.c ), ( "H", atoms.h ), ( "N", atoms.n ), ( "O", atoms.o ), ( "S", atoms.s ) ]
        |> List.map
            (\( element, count ) ->
                if count > 1 then
                    element ++ String.fromInt count

                else if count == 1 then
                    element

                else
                    ""
            )
        |> String.concat


{-| The mass in g/mol, the value printed as molecular weight.
-}
averageMass : Peptide -> Float
averageMass (Peptide _ atoms) =
    toFloat atoms.c * 12.011 + toFloat atoms.h * 1.008 + toFloat atoms.n * 14.007 + toFloat atoms.o * 15.999 + toFloat atoms.s * 32.06


{-| The mass in Da of the molecule made only of the most common isotopes.
-}
monoisotopicMass : Peptide -> Float
monoisotopicMass (Peptide _ atoms) =
    toFloat atoms.c * 12 + toFloat atoms.h * 1.00782503223 + toFloat atoms.n * 14.00307400443 + toFloat atoms.o * 15.99491461957 + toFloat atoms.s * 31.9720711744


{-| The monoisotopic m/z of the ion that carries this many extra protons.
`Nothing` if the charge is less than 1.
-}
mz : Int -> Peptide -> Maybe Float
mz charge peptide =
    if charge < 1 then
        Nothing

    else
        Just (monoisotopicMass peptide / toFloat charge + 1.007276466621)


{-| Only ASCII letters change case: "ß" would become "SS", two serines.
-}
upper : Char -> Char
upper letter =
    if Char.isLower letter then
        Char.toUpper letter

    else
        letter


water : Atoms
water =
    Atoms 0 2 0 1 0


{-| N-terminal COCH3 replaces H.
-}
acetylGroup : Atoms
acetylGroup =
    Atoms 2 2 0 1 0


{-| C-terminal NH2 replaces OH.
-}
amideGroup : Atoms
amideGroup =
    Atoms 0 1 1 -1 0


add : Atoms -> Atoms -> Atoms
add a b =
    Atoms (a.c + b.c) (a.h + b.h) (a.n + b.n) (a.o + b.o) (a.s + b.s)


addIf : Bool -> Atoms -> Atoms -> Atoms
addIf condition part atoms =
    if condition then
        add part atoms

    else
        atoms


addResidue : Char -> Atoms -> Result Error Atoms
addResidue letter atoms =
    residue letter
        |> Maybe.map (add atoms)
        |> Result.fromMaybe (UnknownAminoAcid letter)


{-| The amino acid minus one water.
-}
residue : Char -> Maybe Atoms
residue letter =
    case letter of
        'G' ->
            Just (Atoms 2 3 1 1 0)

        'A' ->
            Just (Atoms 3 5 1 1 0)

        'S' ->
            Just (Atoms 3 5 1 2 0)

        'P' ->
            Just (Atoms 5 7 1 1 0)

        'V' ->
            Just (Atoms 5 9 1 1 0)

        'T' ->
            Just (Atoms 4 7 1 2 0)

        'C' ->
            Just (Atoms 3 5 1 1 1)

        'L' ->
            Just (Atoms 6 11 1 1 0)

        'I' ->
            Just (Atoms 6 11 1 1 0)

        'N' ->
            Just (Atoms 4 6 2 2 0)

        'D' ->
            Just (Atoms 4 5 1 3 0)

        'Q' ->
            Just (Atoms 5 8 2 2 0)

        'K' ->
            Just (Atoms 6 12 2 1 0)

        'E' ->
            Just (Atoms 5 7 1 3 0)

        'M' ->
            Just (Atoms 5 9 1 1 1)

        'H' ->
            Just (Atoms 6 7 3 1 0)

        'F' ->
            Just (Atoms 9 9 1 1 0)

        'R' ->
            Just (Atoms 6 12 4 1 0)

        'Y' ->
            Just (Atoms 9 9 1 2 0)

        'W' ->
            Just (Atoms 11 10 2 1 0)

        _ ->
            Nothing
