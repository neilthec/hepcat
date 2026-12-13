(* Reversible plain-text amplitude export and atomic constructive-model append. *)

(*
HEPCAT - High Energy Physics Constructive Amplitude Tool

Copyright (C) 2026 Neil Christensen

This file is part of HEPCAT.

HEPCAT is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

HEPCAT is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with HEPCAT.  If not, see <https://www.gnu.org/licenses/>.
*)


meRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
Global`$HEPCATpath = FileNameJoin[{meRoot, "source"}];
Get[FileNameJoin[{$HEPCATpath, "HEPCAT.wl"}]];
meChecks = 0; meFailures = {};
SetAttributes[meCheck, HoldRest];
meCheck[name_, assertion_] := Module[{answer},
  meChecks++;
  answer = TimeConstrained[Quiet[Check[assertion, $Failed]], 20, $TimedOut];
  If[!TrueQ[answer], AppendTo[meFailures, name]; Print["FAIL: ", name]]
];
meDirectory = CreateDirectory[];
meWrite[file_, text_] := Export[FileNameJoin[{meDirectory, file}], text, "Text"];
meWrite["prtcls91.mdl", StringRiffle[{
  "Export fixture", "Full Name | P | aP | number | spin2 | mass | width | color | aux | Latex | LatexAnti",
  "electron | e | E | 11 | 1 | Me | 0 | 1 |   | e | E",
  "photon | A.+ | A.- | 22 | 2 | 0 | 0 | 1 |   | A | A",
  "scalar | h | h | 25 | 0 | Me | 0 | 1 |   | h | h", "======"}, "\n"] <> "\n"];
meWrite["vars91.mdl", "Export fixture\nName | Value | Comment\nMe | 3/2 | mass\nEE | 1/3 | coupling\n======\n"];
meWrite["func91.mdl", "Export fixture\nName | Expression\nDoubleEE | 2*EE\n======\n"];
meOriginal = "Export fixture\r\n Amplitudes\r\nSewingModel 0\r\nP1 | P2 | P3 | P4 | Factor | Amplitude/Factor\r\n" <>
  "% retained comment\r\ne | E | A.+ |   | -Sqrt[2]*EE | x12*<12>\r\n" <>
  "e | E | A.- |   | -Sqrt[2]*EE | xt12*[12]\r\n" <>
  "================================================================\r\n";
meFile = FileNameJoin[{meDirectory, "amps91.mdl"}];
CopyFile[FileNameJoin[{meRoot, "models", "amps4.mdl"}], meFile];
meStream = OpenWrite[meFile, CharacterEncoding -> "UTF-8"];
WriteString[meStream, meOriginal];
Close[meStream];
mePermissions = Lookup[Association[FileInformation[meFile]], "UnixPermissionsCode", Missing["Unavailable"]];
meModel = ReadModel[meDirectory, 91];
meMass = ModelParameter[meModel, "Me"];
meCharge = ModelParameter[meModel, "EE"];
meDerived = ModelParameter[meModel, "DoubleEE"];
meScope = ConstructiveDiagrams`Private`modelParameterScope[meDirectory, 91];
meParse[text_] := ConvertAmplitude[{"e", "E", "A.+", 1, text}, meModel[[1]], meScope];
meCheck["shared amplitude arithmetic uses the same scoped spinor and parameter leaves",
  meParse["Shared[<13>;EE;*:1,2;+:3,3;2;^:4,5]"] === meParse["(2*EE*<13>)^2"]];
meOrbit = meParse["LegOrbit[-1.2;A3=3@2;1;Shared[SpinorChain[Spinor[\"Spin\",\"Angle\",1],Spinor[\"Polarization\",\"Angle\",3]]]]"];
meCheck["external exchanges precede a fixed external polarization choice",
  ConstructiveDiagrams`Private`materializeLegOrbit[meOrbit] === meParse["<223]-<123]"]];
meCheck["invalid permutation groups and external slots are rejected",
  AllTrue[{"LegOrbit[-1.2,+2.3;-;1;Shared[1]]", "LegOrbit[-;A1=3;1;Shared[1]]",
    "LegOrbit[+4;-;1;Shared[1]]"}, FailureQ[meParse[#]] &]];
meCheck["invalid shared records are rejected",
  AllTrue[{"Shared[1;+:1,2]", "Shared[1;*:0,1]", "Shared[1;?:1,1]",
    "Shared[1;^:1,1,1]", "Shared[1;;1]", "Shared[1;]", "Shared[]"}, FailureQ[meParse[#]] &]];
meCheck["plain bracket seed preserves the signed permutation and polarization projection",
  meParse["LegOrbit[-1.2;A3=3@2;1;<1,p3>]"] === meOrbit];
meCheck["polarization, explicit endpoint kinds and two types of summed momentum are lossless",
  meParse["<p3,(1+2),s3]"] === SpinorChain[Spinor["Polarization","Angle",3],
    Mom[Multiparticle[1,2]], Spinor["Spin","Square",3]] &&
  meParse["[h1,(p1+p2),3>"] === SpinorChain[Spinor["Helicity","Square",1],
    Mom[1]+Mom[2], Spinor["Helicity","Angle",3]] &&
  FailureQ[meParse["<p4,1>"]]];
meCheck["multi-leg invariants round trip with and without mass",
  meParse["s123/(s123-Me^2)"] === PropDen[Mom[Multiparticle[1,2,3]],0]/
    PropDen[Mom[Multiparticle[1,2,3]],meMass]];
meCheck["long formulas evaluate using the same scoped arithmetic and bracket atoms",
  meParse[StringRiffle[ConstantArray["[p3,2]*EE/(s123-Me^2)",2000],"+"]] ===
    2000 meParse["[p3,2]*EE/(s123-Me^2)"]];
meAngle[i_, j_, left_: "Spin", right_: "Spin"] :=
  SpinorChain[Spinor[left, "Angle", i], Spinor[right, "Angle", j]];
meSquare[i_, j_, left_: "Helicity", right_: "Helicity"] :=
  SpinorChain[Spinor[left, "Square", i], Spinor[right, "Square", j]];
meFour = 2 meCharge^2 meMass meAngle[1, 2] meSquare[3, 4]^2 /
  (PropDen[Mom[Multiparticle[1, 3]], meMass] PropDen[Mom[Multiparticle[1, 4]], meMass]);
meLookupModel = ReplacePart[meModel, 2 -> {
  {"e","E","A.+","A.+",2, meCharge Mom[Multiparticle[1,3]] meSquare[3,4]^2},
  {"e","E","A.-", "",1,0}}];
meCheck["ordinary lookup preserves model parameters, repeated photon slots and powers",
  RetreiveAmplitude[{"A.+","e","A.+","E"},meLookupModel] ===
    2 meCharge Mom[Multiparticle[2,1]] meSquare[1,3]^2];
meCheck["ordinary lookup returns zero for both an absent helicity and a stored zero",
  RetreiveAmplitude[{"e","E","A.+"},meLookupModel] === 0 &&
    RetreiveAmplitude[{"A.-","E","e"},meLookupModel] === 0];
meIndexed = ReplacePart[meModel, 2 -> {{"e","E","A.+",1,
  ColorDelta[ColorIndex[1],ColorIndex[2]] SpinorChain[
    Spinor["Spin","Angle",1,VectorSpinIndex[1,2]],Spinor["Spin","Angle",2]]}}];
meCheck["external color and vector-spin labels move with their particle",
  RetreiveAmplitude[{"A.+","e","E"},meIndexed] === ColorDelta[ColorIndex[2],ColorIndex[3]] SpinorChain[
    Spinor["Spin","Angle",2,VectorSpinIndex[2,2]],Spinor["Spin","Angle",3]]];
meLookupChoices = ReplacePart[meModel, 2 -> {{"e","E","A.+",1,2},{"E","e","A.+",1,3}}];
meCheck["exact ordering has priority and ambiguous permutations fail",
  RetreiveAmplitude[{"E","e","A.+"},meLookupChoices] === 3 &&
  FailureQ[RetreiveAmplitude[{"A.+","e","E"},meLookupChoices]]];
meCheck["raw Feynman rules cannot supply a stored amplitude",
  FailureQ[RetreiveAmplitude[{"e","E","A"}, FeynmanModel[{}, {}, {}, {}]]]];
meAppend = AppendModelAmplitudes[meDirectory, 91,
  {{{"e", "E", "A.+", "A.+"}, meFour}}];
meCheck["append returns a compact path and counts",
  meAppend === <|"File" -> meFile, "Added" -> 1, "Skipped" -> 0|>];
meCheck["atomic append preserves the model's file permissions",
  !MissingQ[mePermissions] &&
    Lookup[Association[FileInformation[meFile]], "UnixPermissionsCode", Missing["Unavailable"]] === mePermissions];
meAfter = FromCharacterCode[BinaryReadList[meFile, "Byte"], "UTF-8"];
meCheck["original sewing declaration, rows, comments and line endings remain unchanged",
  StringStartsQ[meAfter, First[StringSplit[meOriginal, "================================================================"]]] &&
    StringEndsQ[meAfter, "================================================================\r\n"] &&
    !StringContainsQ[StringDelete[meAfter, "\r\n"], "\n"]];
meReload = ReadModel[meDirectory, 91];
meCheck["reloading retrieves the exact amplitude without assigning parameters",
  Last[meReload[[2]]][[-2]] Last[meReload[[2]]][[-1]] === meFour &&
    ModelParameter[meReload, "Me"] === meMass];
meBytes = BinaryReadList[meFile, "Byte"];
meAgain = AppendModelAmplitudes[meDirectory, 91,
  {{{"e", "E", "A.+", "A.+"}, meFour}}];
meCheck["an identical append is idempotent and does not rewrite the file",
  meAgain["Added"] === 0 && meAgain["Skipped"] === 1 && BinaryReadList[meFile, "Byte"] === meBytes];

meFiveParts = {"e", "E", "A.+", "A.+", "A.+"};
meFive = meDerived^3 meAngle[1, 2] meSquare[3, 4]^2 meSquare[4, 5]^2 /
  (PropDen[Mom[Multiparticle[1, 3, 4]], meMass] PropDen[Mom[Multiparticle[2, 5]], meMass]);
meElevenParts = Join[{"e", "E"}, ConstantArray["A.+", 9]];
meEleven = SpinorChain[Spinor["Spin", "Angle", 1], Mom[10], Mom[Multiparticle[3, 10, 11]],
    Spinor["Spin", "Angle", 2]] meSquare[10, 11] /
  PropDen[Mom[Multiparticle[1, 3, 10]], meMass];
meBatch = AppendModelAmplitudes[meDirectory, 91,
  {{meFiveParts, meCharge^3, meFive/meCharge^3}, {meElevenParts, meEleven},
   {ConstantArray["h", 6], meDerived^2/PropDen[Mom[Multiparticle[1, 2, 3]], meMass]}}];
meCheck["batch append accepts arbitrary multiplicity and a separate factor",
  meBatch["Added"] === 3 && meBatch["Skipped"] === 0];
meReload = ReadModel[meDirectory, 91];
meCheck["five-point factor and amplitude read back exactly",
  meReload[[2, -3, -2]] meReload[[2, -3, -1]] === meFive];
meCheck["multi-digit labels and long composite momentum chains survive export",
  meReload[[2, -2, -2]] meReload[[2, -2, -1]] === meEleven];
meCheck["new multiplicities receive readable matching column headers",
  StringContainsQ[Import[meFile, "Text"], "P1 | P2 | P3 | P4 | P5 | Factor | Amplitude/Factor"] &&
    StringContainsQ[Import[meFile, "Text"], "P9 | P10 | P11 | Factor | Amplitude/Factor"]];
meCheck["existing rows retain their ordering and scope",
  Take[meReload[[2]], Length[meModel[[2]]]] === meModel[[2]]];
meCheck["new amplitudes participate in ordinary lookup with typed relabeling",
  RetreiveAmplitude[Thread[{meFiveParts, {5, 4, 3, 2, 1}}], meReload, False, {meI, meJ, meK, meL}] =!= 0];

(* A failed member rejects the entire batch, including previously valid members. *)
meBytes = BinaryReadList[meFile, "Byte"];
meBadEntries = {
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "unknown", "A.+"}, 1}},
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "E", "A.+", "A.+"}, 2 meFour}},
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"E", "e", "A.+", "A.+"}, meFour}},
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "E", "A.+", "A.-"}, meUnknownSymbol}},
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "E", "A.+", "A.-"}, meUnknownHead[1]}},
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "E", "A.+", "A.-"}, Indeterminate}},
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "E", "A.+", "A.-"},
    ModelParameter["EE", "AnotherModel", "Real"]}},
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "E", "A.+", "A.-"},
    ModelParameter["notDeclared", meScope, "Real"]}},
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "E", "A.+", "A.-"},
    SpinorChain[Spinor["Spin|Other", "Angle", 1], Spinor["Spin", "Angle", 2]]}},
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "E", "A.+", "A.-"},
    SpinorChain[Spinor["Spin\nOther", "Angle", 1], Spinor["Spin", "Angle", 2]]}},
  {{{"e", "E"}, 1}}, {1}
};
Do[
  meRejected = AppendModelAmplitudes[meDirectory, 91, meBadEntries[[meIndex]]];
  meCheck["invalid batch fails without any partial write " <> ToString[meIndex],
    FailureQ[meRejected] && BinaryReadList[meFile, "Byte"] === meBytes],
  {meIndex, Length[meBadEntries]}];
meCheck["no temporary amplitude files survive failed batches",
  FileNames[".amps*.tmp", meDirectory] === {}];
meCheck["empty batch is a no-op",
  AppendModelAmplitudes[meDirectory, 91, {}] === <|"File" -> meFile, "Added" -> 0, "Skipped" -> 0|> &&
    BinaryReadList[meFile, "Byte"] === meBytes];
meCheck["malformed public calls fail explicitly",
  AllTrue[{AppendModelAmplitudes[], AppendModelAmplitudes[meDirectory, "91", {}],
    AppendModelAmplitudes[meDirectory, 91, 1]}, FailureQ]];
meCheck["missing model fails without creating an amplitude file",
  FailureQ[AppendModelAmplitudes[meDirectory, 92, {}]] &&
    !FileExistsQ[FileNameJoin[{meDirectory, "amps92.mdl"}]]];
meCheck["typed momentum arguments are not interpreted as compact brackets",
  ConvertAmplitude[Join[meElevenParts, {1, "Mom[10]"}], meModel[[1]], meScope] === Mom[10]];
meCheck["whitespace before typed argument brackets is preserved safely",
  ConvertAmplitude[Join[meElevenParts, {1, "Mom \t[10]"}], meModel[[1]], meScope] === Mom[10] &&
    ConvertAmplitude[Join[meElevenParts, {1, "SpinorChain [Spinor [\"Spin\",\"Angle\",1],Mom [10],Spinor [\"Spin\",\"Square\",2]]"}],
      meModel[[1]], meScope] ===
        SpinorChain[Spinor["Spin", "Angle", 1], Mom[10], Spinor["Spin", "Square", 2]]];
meCheck["parameter names containing legacy-looking substrings are preserved",
  ConvertAmplitude[Join[meFiveParts, {1, "mass12+x12suffix+prefixs12"}],
    meModel[[1]], meScope] === Total[ModelParameter[#, meScope, "Real"] & /@
      {"mass12", "x12suffix", "prefixs12"}]];
meCheck["invalid compact external labels fail without part errors",
  FailureQ[ConvertAmplitude[{"e", "E", "A.+", 1, "[10]"}, meModel[[1]], meScope]]];
meCheck["malformed quotes cannot disappear during legacy notation conversion",
  AllTrue[{"Me\"", "\"Me", "\"bad\\escape\""},
    FailureQ[ConvertAmplitude[{"e", "E", "A.+", 1, #}, meModel[[1]], meScope]] &]];
Do[
  meCompact = meBrackets[[1]] <> "512345" <> meBrackets[[2]];
  meExpected = SpinorChain[Spinor["Helicity", meBrackets[[3]], 5],
    Mom[1], Mom[2], Mom[3], Mom[4], Spinor["Helicity", meBrackets[[4]], 5]];
  meCheck["long compact momentum chain " <> meCompact,
    ConvertAmplitude[Join[meFiveParts, {1, meCompact}], meModel[[1]], meScope] === meExpected],
  {meBrackets, {{"<", ">", "Angle", "Angle"}, {"[", "]", "Square", "Square"},
    {"<", "]", "Angle", "Square"}, {"[", ">", "Square", "Angle"}}}];
meSignedScalar = Times[-1, meCharge + meMass, meDerived + meMass];
meSignedEntries = {{ConstantArray["h", 4], meSignedScalar},
  {ConstantArray["h", 5], (meSignedScalar - meCharge/3)^2 - meDerived}};
meSignedAppend = AppendModelAmplitudes[meDirectory, 91, meSignedEntries];
meCheck["negative products of sums and nested ordinary signs keep their exact factored form",
  AssociationQ[meSignedAppend] && meSignedAppend["Added"] === 2 &&
    (Times @@ Take[#, -2] & /@ Take[ReadModel[meDirectory, 91][[2]], -2]) === Last /@ meSignedEntries];

meRepeated = AppendModelAmplitudes[meDirectory, 91,
  {{{"e", "E", "A.-", "A.-"}, meFour}, {{"e", "E", "A.-", "A.-"}, meFour}}];
meCheck["identical new entries within one batch are written only once",
  meRepeated["Added"] === 1 && meRepeated["Skipped"] === 1];
meBytes = BinaryReadList[meFile, "Byte"];
meWrite["amps91.mdl", FromCharacterCode[meBytes, "UTF-8"] <> "ignored amplitude after separator\n"];
meTrailingBytes = BinaryReadList[meFile, "Byte"];
meCheck["trailing data is rejected instead of silently moving it into the model",
  FailureQ[AppendModelAmplitudes[meDirectory, 91, {}]] &&
    BinaryReadList[meFile, "Byte"] === meTrailingBytes];

(* Complete lower-point amplitudes retain their explicit color once.  These
   algebra fixtures exercise serialization and sewing, not physical residues. *)
meWrite["prtcls93.mdl", StringRiffle[{
  "Colored export fixture", "Full Name | P | aP | number | spin2 | mass | width | color | aux | Latex | LatexAnti",
  "up | u | U | 2 | 1 | Me | 0 | 3 |   | u | U",
  "charm | c | C | 4 | 1 | Me | 0 | 3 |   | c | C",
  "gluon | G.+ | G.- | 21 | 2 | 0 | 0 | 8 |   | G | G",
  "photon | A.+ | A.- | 22 | 2 | 0 | 0 | 1 |   | A | A", "======"}, "\n"] <> "\n"];
meWrite["vars93.mdl", "Colored export fixture\nName | Value | Comment\nMe | 3/2 | mass\nEE | 1/3 | coupling\n======\n"];
meWrite["func93.mdl", "Colored export fixture\nName | Expression\n======\n"];
meWrite["amps93.mdl", "Colored export fixture\nAmplitudes\nP1 | P2 | P3 | P4 | Factor | Amplitude/Factor\n" <>
  "u | U | G.+ |   | EE | 1\nu | U | A.+ |   | EE | 1\n======\n"];
meColorModel = ReadModel[meDirectory, 93];
meColorMass = ModelParameter[meColorModel, "Me"];
meColorCharge = ModelParameter[meColorModel, "EE"];
meCI[n_] := ColorIndex[n];
meInternalColor[label_, dimension_] := ConstructiveDiagrams`Private`colorInternalIndex[label, dimension];
meColorDummies[expression_] := DeleteDuplicates[Cases[expression,
  value_ConstructiveDiagrams`Private`colorInternalIndex :> value, Infinity]];
meFourColor = ColorGenerator[meCI[2], meCI[1], meInternalColor[{5, 6}, 8]] *
  ColorGenerator[meCI[4], meCI[3], meInternalColor[{5, 6}, 8]];
meColoredFour = meColorCharge^2 meFourColor meAngle[1, 2] meSquare[3, 4, "Spin", "Spin"] /
  PropDen[Mom[Multiparticle[1, 2]], meColorMass];
meColorEntries = {
  {{"u", "U", "c", "C"}, meColoredFour},
  {{"u", "U", "G.+", "A.+"}, meColorCharge ColorGenerator[meCI[2], meCI[1], meCI[3]]},
  {ConstantArray["G.+", 4], 0}};
meColorAppend = AppendModelAmplitudes[meDirectory, 93, meColorEntries];
meCheck["complete colored and exact-zero amplitudes append through the public writer",
  AssociationQ[meColorAppend] && meColorAppend["Added"] === 3];
meColorReload = ReadModel[meDirectory, 93];
meCheck["colored model rows round trip with their complete tensor and kinematic expression",
  ListQ[meColorReload] &&
    (Times @@ Take[#, -2] & /@ Take[meColorReload[[2]], -3]) === Last /@ meColorEntries];
meCheck["complete colored entries remain idempotent without rewriting contractions",
  AppendModelAmplitudes[meDirectory, 93, meColorEntries]["Skipped"] === 3];
meColorAllHeads = ColorTrace[meCI[1], meCI[2]] +
  ColorDelta[meCI[1], meCI[2]] ColorStructure[meCI[3], meCI[4], meInternalColor[{"saved", {5, 6}}, 8]] +
  ColorGenerator[meCI[2], meCI[1], meInternalColor[7, 8]];
meColorText = PlainText[meColorAllHeads, "Model"];
meCheck["model text preserves every public color head and dimensioned nested dummy label",
  StringQ[meColorText] && ConstructiveDiagrams`Private`parseModelExpression[
    meColorText, ConstructiveDiagrams`Private`modelParameterScope[meDirectory, 93]] === meColorAllHeads];
meCheck["model text rejects an invalid private color dimension",
  FailureQ[ConstructiveDiagrams`Private`parseModelExpression["ColorInternalIndex[List[1,2],6]", "fixture"]]];
meColorLookup = RetreiveAmplitude[Thread[{{"u", "U", "c", "C"}, {7, 2, 5, 6}}],
  meColorReload, False, {meI, meJ, meK, meL}];
meColorLookupAgain = RetreiveAmplitude[Thread[{{"u", "U", "c", "C"}, {7, 2, 5, 6}}],
  meColorReload, False, {meI, meJ, meK, meL}];
meCheck["complete model lookup relabels external color and momentum slots only",
  Sort[DeleteDuplicates[Cases[meColorLookup, value_ColorIndex :> First[value], Infinity]]] === {2, 5, 6, 7} &&
    !FreeQ[meColorLookup, Mom[Multiparticle[7, 2]]] &&
    !FreeQ[meColorLookup, meAngle[7, 2]] &&
    !FreeQ[meColorLookup, meSquare[5, 6, "Spin", "Spin"]]];
meCheck["independent saved contractions receive noncolliding namespaces on each lookup",
  Length[meColorDummies[meColorLookup]] === 1 &&
    Intersection[meColorDummies[meColorLookup], meColorDummies[meColorLookupAgain]] === {}];
meCheck["freshening preserves both endpoints and their adjoint representation",
  With[{dummy = First[meColorDummies[meColorLookup]]},
    Last[dummy] === 8 && Count[meColorLookup, dummy, Infinity] === 2]];
meSewnLeft = Block[{ConstructiveDiagrams`Private`$colorFactorizationEnabled = True,
    ConstructiveDiagrams`Private`$colorExternalLegs = Range[5]},
  RetreiveAmplitude[{{"u", 1}, {"G.+", 3}, {"A.+", 4}, {"U", Multiparticle[2, 5]}},
    meColorReload, False, {meI, meJ, meK, meL}]];
meSewnRight = Block[{ConstructiveDiagrams`Private`$colorFactorizationEnabled = True,
    ConstructiveDiagrams`Private`$colorExternalLegs = Range[5]},
  RetreiveAmplitude[{{"U", 2}, {"A.+", 5}, {"u", Multiparticle[1, 3, 4]}},
    meColorReload, True, {meI, meJ, meK, meL}]];
meCheck["explicit complete tensors do not acquire another inferred vertex tensor",
  Count[meSewnLeft, _ColorGenerator, Infinity] === 1 &&
    meSewnLeft === meColorCharge ColorGenerator[meInternalColor[{2, 5}, 3], meCI[1], meCI[3]]];
meCheck["complementary lower amplitudes share one canonical cut color port",
  Intersection[meColorDummies[meSewnLeft], meColorDummies[meSewnRight]] ===
    {meInternalColor[{2, 5}, 3]}];
meCheck["sewing the complete amplitude contracts the shared color exactly once",
  ReduceColor[meSewnLeft meSewnRight] ===
    meColorCharge^2 ColorGenerator[meCI[2], meCI[1], meCI[3]]];
meCubicColor = Block[{ConstructiveDiagrams`Private`$colorFactorizationEnabled = True,
    ConstructiveDiagrams`Private`$colorExternalLegs = Range[3]},
  RetreiveAmplitude[{{"u", 1}, {"U", 2}, {"G.+", 3}}, meColorReload,
    False, {meI, meJ, meK, meL}]];
meCheck["elementary cubic rows retain implicit color inference",
  meCubicColor === meColorCharge ColorGenerator[meCI[2], meCI[1], meCI[3]]];
meCheck["a saved exact-zero colored amplitude remains zero without tensor inference",
  Block[{ConstructiveDiagrams`Private`$colorFactorizationEnabled = True,
      ConstructiveDiagrams`Private`$colorExternalLegs = Range[4]},
    RetreiveAmplitude[Thread[{ConstantArray["G.+", 4], Range[4]}], meColorReload,
      False, {meI, meJ, meK, meL}]] === 0];
meBadColorModel = meColorReload;
meBadColorModel[[2, -2, -1]] = ColorGenerator[meCI[2], meCI[1], meCI[4]];
meCheck["a saved tensor cannot attach external color to a colorless leg",
  FailureQ[RetreiveAmplitude[Thread[{{"u", "U", "G.+", "A.+"}, Range[4]}],
    meBadColorModel, False, {meI, meJ, meK, meL}]]];
meBadColorModel[[2, -2, -1]] = ColorGenerator[meCI[2], meCI[1], meCI[99]];
meCheck["a saved tensor rejects an external color slot outside the process",
  FailureQ[RetreiveAmplitude[Thread[{{"u", "U", "G.+", "A.+"}, Range[4]}],
    meBadColorModel, False, {meI, meJ, meK, meL}]]];
meColorChannels = FactorizationAmplitudeChannels[{"u", "U", "G.+", "A.+", "A.+"}, meColorReload];
meCheck["the public five-point factorization path accepts complete colored lower amplitudes",
  ListQ[meColorChannels] && Length[meColorChannels] > 0 && FreeQ[meColorChannels, _Failure] &&
    !FreeQ[meColorChannels, _ColorGenerator]];

(* The strict model is a second copy of the fixture with the same particles
   and lower amplitudes. Only its declared denominator policy changes. *)
meWrite["amps91.mdl", StringReplace[meOriginal, " Amplitudes" -> " Amplitudes [PhysicalPolesOnly]"]];
meStrictLegs = {"e","E","A.+","A.+"};
meStrictBefore = FileHash[meFile];
meCheck["strict writer rejects a photon pair without a three-photon channel atomically",
  MatchQ[AppendModelAmplitudes[meDirectory, 91, {{meStrictLegs, meFour / meSquare[3,4]^3}}],
    Failure["NonphysicalModelDenominators", _]] && FileHash[meFile] === meStrictBefore];
meStrictAudit[expression_] := ConstructiveDiagrams`Private`modelNonphysicalDenominators[
  meStrictLegs, expression, meModel[[1]], meModel[[2]]];
meRadiation = SpinorChain[Spinor["Helicity", "Square", 3], Mom[1], Spinor["Helicity", "Angle", 3]];
meCheck["strict writer accepts radiation on a massive leg and the complementary physical channel",
  meStrictAudit[1/(meRadiation PropDen[Mom[Multiparticle[2,4]],meMass])] === {}];
meCheck["ordinary invariant spellings have the same pole audit as typed propagators",
  meStrictAudit[1/(MomProd[1,3] (Mandelstahm[2,4] - meMass^2))] === {} &&
    meStrictAudit[1/(Mom[Multiparticle[1,3]]^2 - meMass^2)] === {} &&
    meStrictAudit[1/MomProd[3,4]] =!= {}];
meCheck["strict writer rejects a shifted denominator and an incorrect exchange mass",
  Length[meStrictAudit[1/(PropDen[Mom[Multiparticle[1,3]], 0] (meRadiation + meMass^2))]] === 2];
meCheck["strict writer accepts an expression with physical propagators",
  AssociationQ[AppendModelAmplitudes[meDirectory, 91, {{meStrictLegs, meFour}}]]];

DeleteDirectory[meDirectory, DeleteContents -> True];
Print["Model export checks: ", meChecks, "; failures: ", Length[meFailures]];
If[meFailures =!= {}, Print[meFailures]; Exit[1]];
Print["HEPCAT_TEST_COMPLETED:model-export-tests.wl"];
Quit[0];
