module PeptideMassTest exposing (suite)

import Expect exposing (FloatingPointTolerance(..))
import PeptideMass exposing (Error(..), Options, plain)
import Test exposing (Test, describe, test)


type alias Listed =
    { cid : Int, letters : String, options : Options, formula : String, average : Float, monoisotopic : Float }


{-| Formula, molecular weight and monoisotopic mass as listed by PubChem.
-}
pubchem : List Listed
pubchem =
    [ Listed 439201 "RPPGFSPFR" plain "C50H73N15O11" 1060.2 1059.56139820
    , Listed 172198 "DRVYIHPF" plain "C50H71N13O12" 1046.2 1045.53451475
    , Listed 443363 "YGGFM" plain "C27H35N5O7S" 573.7 573.22571964
    , Listed 9941957 "GEPPPGKPADDAGLV" plain "C62H98N16O22" 1419.5 1418.7041588
    , Listed 9811102 "MEHFPGP" plain "C37H51N9O10S" 813.9 813.34796003
    , Listed 36511 "RPKPQQFFGLM" { plain | amide = True } "C63H98N18O13S" 1347.6 1346.72814642
    , Listed 16133648 "GIGAVLKVLTTGLPALISWIKRKRQQ" { plain | amide = True } "C131H229N39O31" 2846.5 2844.7541717
    , Listed 439302 "CYIQNCPLG" { plain | amide = True, disulfides = 1 } "C43H66N12O12S2" 1007.2 1006.43645793
    , Listed 644077 "CYFQNCPRG" { plain | amide = True, disulfides = 1 } "C46H65N15O12S2" 1084.2 1083.43785491
    , Listed 16130571 "SDAAVDTSSEITTKDLKEKKEVVEEAEN" { plain | acetyl = True } "C129H215N33O55" 3108.3 3106.5041280
    ]


free : List ( String, String )
free =
    [ ( "G", "C2H5NO2" )
    , ( "A", "C3H7NO2" )
    , ( "S", "C3H7NO3" )
    , ( "P", "C5H9NO2" )
    , ( "V", "C5H11NO2" )
    , ( "T", "C4H9NO3" )
    , ( "C", "C3H7NO2S" )
    , ( "L", "C6H13NO2" )
    , ( "I", "C6H13NO2" )
    , ( "N", "C4H8N2O3" )
    , ( "D", "C4H7NO4" )
    , ( "Q", "C5H10N2O3" )
    , ( "K", "C6H14N2O2" )
    , ( "E", "C5H9NO4" )
    , ( "M", "C5H11NO2S" )
    , ( "H", "C6H9N3O2" )
    , ( "F", "C9H11NO2" )
    , ( "R", "C6H14N4O2" )
    , ( "Y", "C9H11NO3" )
    , ( "W", "C11H12N2O2" )
    ]


suite : Test
suite =
    describe "PeptideMass"
        [ describe "matches PubChem" (List.map matches pubchem)
        , test "free amino acids" <|
            \_ ->
                List.map (\( letter, _ ) -> formulaOf plain letter) free
                    |> Expect.equal (List.map (\( _, formula ) -> Ok formula) free)
        , test "ignores case and spaces" <|
            \_ ->
                PeptideMass.fromString plain " drvy ihpf\n"
                    |> Result.map PeptideMass.sequence
                    |> Expect.equal (Ok "DRVYIHPF")
        , test "m/z at charge 1" <| \_ -> mzOf 1 |> Expect.within (Absolute 0.0005) 1046.5418
        , test "m/z at charge 2" <| \_ -> mzOf 2 |> Expect.within (Absolute 0.0005) 523.7745
        , test "no m/z without a charge" <|
            \_ ->
                PeptideMass.fromString plain "GG"
                    |> Result.map (PeptideMass.mz 0)
                    |> Expect.equal (Ok Nothing)
        , rejects "nothing" plain " " Empty
        , rejects "X" plain "GXG" (UnknownAminoAcid 'X')
        , rejects "ß" plain "Gß" (UnknownAminoAcid 'ß')
        , rejects "a bond with one cysteine" { plain | disulfides = 1 } "GCG" InvalidDisulfides
        , rejects "a negative number of bonds" { plain | disulfides = -1 } "CC" InvalidDisulfides
        ]


matches : Listed -> Test
matches listed =
    test ("CID " ++ String.fromInt listed.cid) <|
        \_ ->
            case PeptideMass.fromString listed.options listed.letters of
                Ok peptide ->
                    Expect.all
                        [ PeptideMass.formula >> Expect.equal listed.formula
                        , PeptideMass.averageMass >> Expect.within (Absolute 0.06) listed.average
                        , PeptideMass.monoisotopicMass >> Expect.within (Absolute 0.0005) listed.monoisotopic
                        ]
                        peptide

                Err error ->
                    Expect.fail (PeptideMass.errorToString error)


rejects : String -> Options -> String -> Error -> Test
rejects name options letters error =
    test ("rejects " ++ name) <| \_ -> formulaOf options letters |> Expect.equal (Err error)


formulaOf : Options -> String -> Result Error String
formulaOf options letters =
    PeptideMass.fromString options letters |> Result.map PeptideMass.formula


mzOf : Int -> Float
mzOf charge =
    PeptideMass.fromString plain "DRVYIHPF"
        |> Result.toMaybe
        |> Maybe.andThen (PeptideMass.mz charge)
        |> Maybe.withDefault 0
