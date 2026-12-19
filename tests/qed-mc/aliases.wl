(* Run with a separate Wolfram kernel, from the repository root. *)
Get[FileNameJoin[{Directory[], "source", "HEPCAT.wl"}]];
particles = {
  <|"Name" -> "e", "AntiName" -> "E", "PDG" -> 11|>,
  <|"Name" -> "A", "AntiName" -> "A", "PDG" -> 22|>,
  <|"Name" -> "u", "AntiName" -> "U", "PDG" -> 2|>
};
cuts = <|"BeamEnergy" -> 500, "pta" -> 10, "ptl" -> 10, "ptj" -> 20,
  "etaa" -> 2.5, "etal" -> 2.5, "etaj" -> 5, "draa" -> .4, "dral" -> .4,
  "drll" -> .4, "draj" -> .4, "drjl" -> .4, "drjj" -> .4|>;
session[final_] := Module[{ids = Join[{11, -11}, final]},
  ConstructiveDiagrams`Private`spinasCalcHEPSessionDefaults[<|
    "Particles" -> particles, "IntegrationCuts" -> cuts,
    "PhysicalMasses" -> (If[Abs[#] == 11, .0005, 0] & /@ ids),
    "Legs" -> (<|"PDG" -> #|> & /@ ids)|>]];
ids = {11, -11, 22, 22, 22, 2, -2};
card = session[ids];
expected = {"T(a)", "Y(a)", "T(l)", "Y(l)", "T(j)", "Y(j)",
  "J(a,a)", "J(a,j)", "J(j,j)", "Udr(a,l)", "Udr(j,l)", "Udr(l,l)"};
mapped = session[{-11,11,-11,11,22}];
If[!StringContainsQ[mapped, "#Vegas_calls 100000x6 200000x6\n#Kinematical_scheme\n12 -> 7 , 3456\n3456 -> 4 , 356\n356 -> 3 , 56\n56 -> 6 , 5\n\n#END"] ||
    !StringContainsQ[session[{11,-11,22,22,22}], "12 -> 5 , 3467\n3467 -> 6 , 347\n347 -> 7 , 34\n34 -> 3 , 4"] ||
    StringContainsQ[session[{11,11,22,22,22}], "#Kinematical_scheme"] ||
    !StringContainsQ[session[{22,22}], "#Vegas_calls 20000x3 100000x24"] ||
    !StringContainsQ[session[{22,22,22,22}], "#Vegas_calls 20000x3 150000x4"] ||
    !StringContainsQ[session[{11,-11,22}], "#Vegas_calls 20000x3 150000x4"] ||
    !StringContainsQ[card, "#Vegas_calls 20000x10 100000x6"] || !StringQ[card] || !AllTrue[expected, StringCount[card, #] == 1 &] ||
    StringContainsQ[card, "Udr" ~~ DigitCharacter] || session[Reverse[ids]] =!= card,
  Print[card]; Exit[1]];
Print["CalcHEP alias and ordering checks passed."];
