(* Read only the current batch of HEPCAT expressions. Nothing is evaluated. *)
$HistoryLength = 0;
Get[FileNameJoin[{"source", "HEPCAT.wl"}]];
Module[{files, parsed},
  files = FileNames["*.wl", Environment["HEPCAT_FORMULAS"]];
  If[Length[files] == 0, Exit[1]];
  Do[
    parsed = Check[ToExpression[Import[file, "Text"], InputForm, HoldComplete], $Failed];
    If[!MatchQ[parsed, HoldComplete[{{(ConstructiveDiagrams`Mass[_Integer] -> _)..}, _}]] ||
        !FreeQ[parsed, $Failed | Indeterminate | ComplexInfinity],
       Print["Invalid HEPCAT expression in ", file]; Exit[2]],
    {file, files}];
  Print["Parsed ", Length[files], " formulas."]];
Exit[0];
