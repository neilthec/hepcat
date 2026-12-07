(* Test Monte Carlo settings through the fixed-helicity and family exporters.
   These source-only exports need neither numerical libraries nor generators. *)
cutRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
Global`$HEPCATpath = FileNameJoin[{cutRoot, "source"}];
Get[FileNameJoin[{$HEPCATpath, "HEPCAT.wl"}]];
$HistoryLength = 0;
cutDirectory = CreateDirectory[];
cutFailures = {};
SetAttributes[cutCheck, HoldRest];
cutCheck[name_, assertion_] := If[!TrueQ[assertion], AppendTo[cutFailures, name]; Print["FAIL: ", name]];
cutPath[name_] := FileNameJoin[{cutDirectory, name}];
(* An installation marker and interpreter availability stub allow a source-only
   export to emit the real MadEvent configuration without running MadGraph. *)
cutMG = CreateDirectory[cutPath["MadGraph"]];
CreateDirectory[FileNameJoin[{cutMG, "bin"}]];
Export[FileNameJoin[{cutMG, "bin", "mg5_aMC"}], "#!/usr/bin/env python3\n", "Text"];
cutWrite[args___] := Block[{ConstructiveDiagrams`Private`spinasMadGraphPython = Function[{directory}, "/source-only/python3"]},
  WriteSPINASProcess[args, "MadGraphDirectory" -> cutMG, "MadGraphModel" -> "sm", "ReturnDetails" -> True]];
cutSettings = <|"BeamEnergy" -> 65, "pta" -> 12, "etaa" -> 2, "draa" -> 1/4|>;
cutDefaults = <|"BeamEnergy" -> 500, "pta" -> 10, "ptj" -> 20, "ptl" -> 10,
  "etaa" -> 5/2, "etaj" -> 5, "etal" -> 5/2, "draa" -> 2/5, "drjj" -> 2/5,
  "drll" -> 2/5, "draj" -> 2/5, "dral" -> 2/5, "drjl" -> 2/5|>;
cutQED = ReadModel[FileNameJoin[{cutRoot, "models"}], 3];
cutSM = ReadModel[FileNameJoin[{cutRoot, "models"}], 1];
cutSession[project_] := Import[project["Files"]["CalcHEPSessionDefaults"], "Text"];
cutMadEvent[project_] := Import[project["Files"]["MadEventConfiguration"], "RawJSON"];
cutManifest[project_] := Import[project["Files"]["Manifest"], "RawJSON"];
cutBounds[session_, parameter_] := FirstCase[
  (StringTrim /@ StringSplit[#, "|"]) & /@ StringSplit[session, "\n"],
  {"", parameter, lower_, upper_} :> {lower, upper}, Missing["Cut"]];
cutFieldMatchQ[a_, b_] := AssociationQ[a] && Sort[Keys[a]] === Sort[Keys[b]] &&
  AllTrue[Keys[b], TrueQ[a[#] == b[#]] &];
cutAlias[session_, alias_] := Module[{line},
  line = SelectFirst[StringSplit[session, "\n"], StringStartsQ[#, " " <> alias <> "      |"] &, ""];
  If[line === "", {}, Sort[StringTrim /@ StringSplit[StringSplit[line, "|"][[2]], ","]]]];
cutValidationFreeQ[manifest_] := AllTrue[{"CalcHEPValidation", "MadGraphValidation"},
  AssociationQ[manifest[#]] && !KeyExistsQ[manifest[#], "IntegrationCuts"] &];

(* e- mu+ -> gamma gamma vanishes by lepton flavor. The mass overrides give
   exact beam momenta of 63 and 60 GeV at 65 GeV per beam, in this order. *)
cutSingle = cutWrite[cutPath["fixed"], {"A.+", "M", "A.-", "e"}, 0, cutSM,
  "IncomingLegs" -> {4, 2}, "ParameterRules" -> {"Me" -> 16, "Mm" -> 25},
  "IntegrationCuts" -> cutSettings];
cutCheck["single source export succeeds", AssociationQ[cutSingle]];
If[AssociationQ[cutSingle],
  cutText = cutSession[cutSingle];
  cutCheck["beam momenta use the selected incoming masses in physical order",
    StringContainsQ[cutText, "inP1=63 inP2=60 "]];
  cutCheck["both integrators receive the requested photon cuts", And[
    cutFieldMatchQ[cutMadEvent[cutSingle]["IntegrationCuts"], Join[cutDefaults, cutSettings]],
    cutBounds[cutText, "T(a)"] === {"12", ""} && cutBounds[cutText, "Y(a)"] === {"-2", "2"} &&
      cutBounds[cutText, "J(a,a)"] === {"0.25", ""}]];
  cutCheck["aliases use the numerical SM's photon, light jets and charged leptons",
    cutAlias[cutText, "a"] === {"A"} &&
    cutAlias[cutText, "j"] === Sort[{"G", "u", "U", "d", "D", "c", "C", "s", "S"}] &&
    cutAlias[cutText, "l"] === Sort[{"e", "E", "m", "M", "l", "L"}]];
  cutCheck["integration settings do not restrict independent matrix-element validation",
    cutValidationFreeQ[cutManifest[cutSingle]]]];

(* Zero-valued test amplitudes keep these public source exports inexpensive. *)
cutFamily = {Join[{"e", "E"}, #], 0} & /@ Tuples[{"A.+", "A.-"}, 2];
cutExport[name_, opts___] := cutWrite[cutPath[name], {"e", "E"} -> {"A", "A"},
  cutFamily, cutQED, opts];
cutAutomatic = cutExport["family"];
cutCheck["family export automatically shares photon defaults", AssociationQ[cutAutomatic] &&
  cutFieldMatchQ[cutMadEvent[cutAutomatic]["IntegrationCuts"], cutDefaults] &&
  cutBounds[cutSession[cutAutomatic], "T(a)"] === {"10", ""} &&
  cutValidationFreeQ[cutManifest[cutAutomatic]]];
cutNone = cutExport["without", "IntegrationCuts" -> None];
cutCheck["None omits both integration presets and retains QED aliases",
  AssociationQ[cutNone] && !KeyExistsQ[cutMadEvent[cutNone], "IntegrationCuts"] &&
  StringFreeQ[cutSession[cutNone], "#Cuts" | "#Initial_state"] &&
  cutAlias[cutSession[cutNone], "a"] === {"A"} &&
  cutAlias[cutSession[cutNone], "l"] === Sort[{"e", "E"}] && cutAlias[cutSession[cutNone], "j"] === {}];
cutDisabled = cutExport["disabled", "IntegrationCuts" -> <|"pta" -> 0, "etaa" -> -1, "draa" -> 0|>];
cutCheck["the same photon thresholds can be disabled individually in both integrators",
  AssociationQ[cutDisabled] && cutFieldMatchQ[cutMadEvent[cutDisabled]["IntegrationCuts"],
    Join[cutDefaults, <|"pta" -> 0, "etaa" -> -1, "draa" -> 0|>]] &&
    AllTrue[{"T(a)", "Y(a)", "J(a,a)"}, MissingQ[cutBounds[cutSession[cutDisabled], #]] &]];
Do[
  cutResult = cutExport["invalid", "IntegrationCuts" -> invalid];
  cutCheck["invalid integration settings (" <> First[Keys[invalid]] <> ") fail before writing",
    MatchQ[cutResult, Failure["IntegrationCuts", _]] && !DirectoryQ[cutPath["invalid"]]],
  {invalid, {<|"unknown" -> 1|>, <|"pta" -> -1|>, <|"BeamEnergy" -> 10^-9|>}}];

(* In e- gamma -> electron + photon, the outgoing physical legs are 3 and 4.
   Their angular separation uses the same rapidities as the MadEvent cut. *)
cutMixed = cutWrite[cutPath["mixed"], {"e", "A.+", "E", "A.-"}, 0, cutSM];
cutCheck["charged final states receive the matching cuts",
  AssociationQ[cutMixed] && cutFieldMatchQ[cutMadEvent[cutMixed]["IntegrationCuts"], cutDefaults] &&
    With[{session = cutSession[cutMixed]},
      cutBounds[session, "Y(l)"] === {"-2.5", "2.5"} &&
      cutBounds[session, "T(l)"] === {"10", ""} &&
      cutBounds[session, "Udr3_4"] === {"0.4", ""}]];
(* Inspect the session writer directly for jets. The numerical integration
   adapters currently accept only colorless matrix elements. *)
cutJetSession = ConstructiveDiagrams`Private`spinasCalcHEPSessionDefaults[<|
  "IntegrationCuts" -> cutDefaults, "Particles" -> {
    <|"Name" -> "u", "AntiName" -> "U", "PDG" -> 2|>,
    <|"Name" -> "G", "AntiName" -> "G", "PDG" -> 21|>,
    <|"Name" -> "A", "AntiName" -> "A", "PDG" -> 22|>},
  "PhysicalMasses" -> {0, 0, 0, 0, 0, 0},
  "Legs" -> (<|"PDG" -> #|> & /@ {11, -11, 2, -2, 21, 22})|>];
cutCheck["light-quark and gluon cuts match the MadEvent jet defaults",
  cutAlias[cutJetSession, "j"] === Sort[{"u", "U", "G"}] &&
  cutBounds[cutJetSession, "T(j)"] === {"20", ""} && cutBounds[cutJetSession, "Y(j)"] === {"-5", "5"} &&
  cutBounds[cutJetSession, "J(j,j)"] === {"0.4", ""} && cutBounds[cutJetSession, "J(a,j)"] === {"0.4", ""}];

If[cutFailures === {}, DeleteDirectory[cutDirectory, DeleteContents -> True];
  Print["HEPCAT_TEST_COMPLETED:spinas-integration-cuts-tests.wl"],
  Print["Exported test files: ", cutDirectory]];
Quit[If[cutFailures === {}, 0, 1]];
