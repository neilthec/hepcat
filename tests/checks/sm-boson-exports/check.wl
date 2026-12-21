(* Load HEPCAT before reading the exported expressions. No dynamic
   loop integral is evaluated. The three tree controls use model 1. *)
$HistoryLength = 0;
Get[FileNameJoin[{"source", "HEPCAT.wl"}]];

Module[{folder, files, count, sm, bindings, controls, names, keys, examples,
        color, parsed, value, residual = 0, actual, expected, rule, rows = 0},
  folder = Environment["HEPCAT_PAIR_PROJECT"];
  count = FromDigits[Environment["HEPCAT_PAIR_BORN"]];
  files = Sort@FileNames["*.wl", FileNameJoin[{folder, "formulas"}]];
  If[count > 0,
    sm = ReadModel[FileNameJoin[{Directory[], "models"}], 1];
    bindings = ModelParameterRules[sm];
    controls = Import[FileNameJoin[{folder, "born.tsv"}], "Lines"];
    examples = (ToExpression /@ StringSplit[#, "\t"]) & /@ controls;
    names = {"FirstX", "FirstY", "FirstL", "SecondX", "SecondY", "SecondL",
             "Fermion", "Antifermion"};
    keys = Symbol["HEPCATNative`Symbols`LoopInput" <> #] & /@ names;
    color = 0
  ];
  Do[
    parsed = Check[ToExpression[Import[file, "Text"], InputForm, HoldComplete], $Failed];
    If[!MatchQ[parsed, HoldComplete[{{
          ConstructiveDiagrams`Mass[1] -> _, ConstructiveDiagrams`Mass[2] -> _,
          ConstructiveDiagrams`Mass[3] -> _, ConstructiveDiagrams`Mass[4] -> _}, _}]] ||
       !FreeQ[parsed, $Failed | Indeterminate | ComplexInfinity],
      Print["Invalid formula or ordered mass rules in ", file]; Exit[2]];
    If[count > 0 && StringEndsQ[file, ".tree.wl"],
      ++color;
      (* The export names model SM. ReadModel gives this instance a unique key. *)
      value = parsed /. ConstructiveDiagrams`ModelParameter[name_String, "SM", "Real"] :>
        (ModelParameter[sm, name] /. bindings);
      Do[
        If[data[[1]] != color, Continue[]];
        rule = Join[{HEPCATNative`Symbols`LoopS -> data[[2]]^2,
                     HEPCATNative`Symbols`LoopCosTheta -> data[[3]]/100},
                    Thread[keys -> data[[5 ;; 12]]]];
        actual = N[data[[4]] Last[ReleaseHold[value /. rule]], 32];
        expected = data[[13]] + I data[[14]];
        If[!TrueQ[NumericQ[actual] && Abs[actual - expected] < 10^-12],
          Print["Tree mismatch in ", file, " at ", data]; Exit[3]];
        residual = Max[residual, Abs[actual - expected]];
        ++rows,
        {data, examples}]
    ],
    {file, files}];
  If[rows != count, Print["Incomplete Born check"]; Exit[4]];
  Print["CHECKED ", Length[files], " ", rows, " ",
        If[rows == 0, "-", ToString[N[residual], InputForm]]]
];
Exit[0];
