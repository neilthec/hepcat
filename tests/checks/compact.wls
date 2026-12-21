(* Run WolframKernel -script tests/checks/compact.wls /absolute/path/to/test_compact *)
args = If[Length[$ScriptCommandLine] >= 2, $ScriptCommandLine, $CommandLine];
binary = ExpandFileName[Last[args]];
probe = RunProcess[{binary, "--roundtrip"}];
If[probe["ExitCode"] =!= 0, Print[probe["StandardError"]]; Exit[1]];
HEPCATNative`Local`v[1] = 43;
HEPCATNative`Local`vv[1] = 47;
before = DownValues[HEPCATNative`Local`vv];
result = Block[{$Context = "Probe`", $ContextPath = {"System`"}},
    Check[ToExpression[probe["StandardOutput"], InputForm], $Failed]];
ok = ListQ[result] && Length[result] == 3 &&
     SameQ[result[[1]], result[[2]]] && SameQ[result[[1, 2]], result[[3]]] &&
     result[[3, 5]] === 43 && SameQ[before, DownValues[HEPCATNative`Local`vv]];
Print["Compact Mathematica input agrees with the full expression and preserves external definitions. ", ok];
Exit[If[TrueQ[ok], 0, 1]];
