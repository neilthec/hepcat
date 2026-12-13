(* A split table and its single-file equivalent must give exactly the same model. *)
mpRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
Get[FileNameJoin[{mpRoot, "source", "HEPCAT.wl"}]];

mpDir = CreateDirectory[];
mpWrite[name_, lines_] := Export[FileNameJoin[{mpDir, name}],
  StringRiffle[lines, "\n"] <> "\n", "Text"];
mpRead[] := ReadModel[mpDir, 91];
mpFailures = {};
mpChecks = 0;
mpCheck[name_, result_] := (
  ++mpChecks;
  If[!TrueQ[result], AppendTo[mpFailures, name]]);
mpWrite["prtcls91.mdl", {
  "Full Name | P | aP | number | spin2 | mass | width | color | aux | LaTeX(A) | LaTeX(A+)",
  "scalar | h | h | 25 | 0 | Mh | 0 | 1 | | h | h",
  "electron | e | E | 11 | 1 | Me | 0 | 1 | | e | E", "======"}];
mpWrite["vars91.mdl", {
  "Name | Value | Comment", "EE | 3 | coupling", "Mh | 2 | scalar mass", "Me | 1 | electron mass", "======"}];
mpWrite["func91.mdl", {"Name | Expression", "======"}];
mpBase = {"P1 | P2 | P3 | P4 | Factor | Amplitude/Factor", "h | h | h | | EE | 1"};
mpPart1 = {"P1 | P2 | P3 | P4 | Factor | Amplitude/Factor", "h | h | h | h | EE | Mh"};
mpPart2 = {"% omit | this | comment | row | 0 | 0", "e | E | h | h | -EE | <12>"};
mpSix = {"h | h | h | h | h | h | EE | Shared[2;Mh;*:1,2]"};
mpDeclaration = "AmplitudeParts 4 2 2";
mpMain[decls_] := mpWrite["amps91.mdl", Join[decls, mpBase, {"======"}]];
mpFirst[lines_] := mpWrite["amps91.4.1.mdl", Append[lines, "======"]];
mpStreams = Streams[];
mpWrite["amps91.mdl", Join[mpBase, mpPart1, mpPart2, mpSix, {"======"}]];
mpOriginal = mpRead[];
mpMain[{mpDeclaration, "SewingModel 1", "Sewing4 h h h h", "AmplitudeParts 6 1 1"}];
mpFirst[mpPart1];
mpWrite["amps91.4.2.mdl", Append[mpPart2, "======"]];
mpCheck["missing part", MatchQ[mpRead[], Failure["ModelFileUnavailable", _]]];
mpWrite["amps91.6.1.mdl", Append[mpSix, "======"]];
mpModel = mpRead[];
mpCheck["native sewing flags preserve the same model including row order and parameter scopes",
  mpOriginal === mpModel && Length[mpModel[[2]]] == 4];
mpCheck["retrieve shared expression from a part",
  RetreiveAmplitude[ConstantArray["h", 6], mpModel] ===
    2 ModelParameter[mpModel, "EE"] ModelParameter[mpModel, "Mh"]];
mpCheck["retrieve relabeled spinors from the second part",
  RetreiveAmplitude[{"h", "e", "E", "h"}, mpModel] ===
    RetreiveAmplitude[{"h", "e", "E", "h"}, mpOriginal]];
mpMain[{}];
mpCheck["ignore undeclared neighboring files", Length[mpRead[][[2]]] === 1];
Do[
  mpMain[decls];
  mpCheck[decls, MatchQ[mpRead[], Failure["InvalidAmplitudeParts", _]]],
  {decls, {{mpDeclaration, mpDeclaration}, {"AmplitudeParts 4 2 3"}, {"AmplitudeParts 2 1 1"},
    {"AmplitudeParts 4 2 1"}, {"AmplitudeParts 4 0 1"}, {"AmplitudeParts 4 2"},
    {"AmplitudeParts 4 2 2 extra"}, {"AmplitudeParts 4 +2 2"}, {"AmplitudeParts 4 ../../x 2"},
    {"AmplitudeParts 4 2 2|"}}}];
mpWrite["amps91.mdl", Join[mpBase, {mpDeclaration, "======"}]];
mpCheck["late declaration", FailureQ[mpRead[]]];
mpMain[{mpDeclaration}];
Do[
  mpFirst[bad];
  mpCheck[bad, MatchQ[mpRead[], Failure["InvalidAmplitudeParts", _]]],
  {bad, {{}, {First[mpPart1]}, mpSix, {Last[mpBase]}, {"|h|h|h|h|1|1"},
    Prepend[mpPart1, mpDeclaration]}}];
mpWrite["amps91.4.1.mdl", mpPart1];
mpCheck["missing part terminator", MatchQ[mpRead[], Failure["UnterminatedModelFile", _]]];
mpCheck["all streams closed", Streams[] === mpStreams];
DeleteDirectory[mpDir, DeleteContents -> True];
Print[mpChecks, " amplitude part checks. Failures ", mpFailures];
If[mpChecks =!= 24 || mpFailures =!= {}, Quit[1]];
Print["HEPCAT_TEST_COMPLETED:model-parts-tests.wl"];
Quit[0];
