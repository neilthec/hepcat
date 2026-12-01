(* Audit executable notebook cells without evaluating stored front-end output. *)
testsDirectory = DirectoryName[DirectoryName[$InputFileName]];
notebooks = FileNames["*-construction*.nb", testsDirectory];
inventory = Import[FileNameJoin[{testsDirectory, "SM-5-point", "inventory.json"}], "RawJSON"];
caseIDs = {}; familyIDs = {}; errors = {};
Do[
  document = Get[path];
  If[Head[document] =!= Notebook, AppendTo[errors, {path, "Unreadable notebook"}]; Continue[]];
  cells = Cases[document, Cell[body_, "Input" | "Code", opts___] :>
    {Switch[body, _String, body, BoxData[_String], First[body],
       _, StringJoin[Cases[body, _String, Infinity]]], CellTags /. {opts} /. CellTags -> ""}, Infinity];
  Do[
    {code, tag} = input;
    If[StringContainsQ[code, RegularExpression[
      "(?<![a-zA-Z0-9])(?:Import|OpenRead|ReadList|BinaryRead|RunProcess|NotebookEvaluate)\\s*\\[|Private`|~/code/|/Users/"]],
      AppendTo[errors, {FileNameTake[path], tag, "External input or private implementation"}]];
    If[StringContainsQ[code, "Get["] && !StringContainsQ[code, "\"HEPCAT.wl\""],
      AppendTo[errors, {FileNameTake[path], tag, "Unexpected package load"}]];
    If[StringStartsQ[tag, "sm5-construction-"],
      id = StringDrop[tag, StringLength["sm5-construction-"]]; AppendTo[caseIDs, id];
      If[!StringContainsQ[code, "ConstructAmplitude["] || !StringContainsQ[code, "RetreiveAmplitude["] || !StringContainsQ[code, "CheckAmplitudes["] || !StringContainsQ[code, "\"FeynmanModel\" -> smFeynman"],
        AppendTo[errors, {tag, "Missing public construction or independent validation"}]]];
    If[StringStartsQ[tag, "sm5-export-"],
      AppendTo[familyIDs, StringDrop[tag, StringLength["sm5-export-"]]];
      If[!StringContainsQ[code, " = WriteSPINASProcess["], AppendTo[errors, {tag, "Missing live export"}]]],
    {input, cells}];
  Clear[document, cells]; ClearSystemCache[],
  {path, notebooks}];
If[Sort[caseIDs] =!= Sort[Lookup[inventory["Cases"], "ID"]] ||
   Sort[familyIDs] =!= Sort[Lookup[inventory["Families"], "ID"]],
  AppendTo[errors, "Missing or duplicate SM five-point process or family"]];
Print[Length[notebooks], " notebooks, ", Length[caseIDs], " five-point cases, ",
  Length[familyIDs], " family exports. Errors: ", errors];
If[errors === {}, Print["HEPCAT_TEST_COMPLETED:standalone-amplitude-notebooks-tests.wl"]];
Exit[If[errors === {}, 0, 1]];
