(* Export the model 4 eeAAA example from examples/QED-construction.nb.
   From the repository root run WolframKernel -script tests/qed-mc/wolfram.wl.
   The export must be fresh. Build both numerical targets separately with
   cmake -S . -B build and cmake --build build --target n_calchep eeAAA_madevent_process
   in tests/results/qed-mc/wolfram/eeAAA. Use the integration commands in examples/README.md. *)
hepcatDirectory = Directory[];
Get[FileNameJoin[{hepcatDirectory, "source", "HEPCAT.wl"}]];

installDirectory = ParentDirectory[hepcatDirectory];
modelDirectory = FileNameJoin[{hepcatDirectory, "models"}];
referenceDirectory = FileNameJoin[{modelDirectory, "reference", "calchep"}];
outputDirectory = FileNameJoin[{hepcatDirectory, "tests", "results", "qed-mc", "wolfram", "eeAAA"}];
If[FileExistsQ[outputDirectory], Print["Use a fresh output directory."]; Exit[1]];
vertices = ReadModel[modelDirectory, 3];
catalog = ReadModel[modelDirectory, 4];
helicityProcesses = {
  {"e", "E", "A.+", "A.+", "A.+"},
  {"e", "E", "A.+", "A.+", "A.-"},
  {"e", "E", "A.+", "A.-", "A.-"},
  {"e", "E", "A.-", "A.-", "A.-"}
};
entries = {#, RetreiveAmplitude[#, catalog]} & /@ helicityProcesses;
If[!FreeQ[entries, $Failed], Exit[1]];

project = WriteSPINASProcess[
  outputDirectory, {"e", "E"} -> {"A", "A", "A"}, entries, vertices,
  "ProcessName" -> "eeAAA", "SPINASDirectory" -> FileNameJoin[{installDirectory, "spinas"}],
  "CodeStyle" -> "Readable", "Build" -> False, "Overwrite" -> True,
  "IntegrationCuts" -> Automatic,
  "CalcHEPDirectory" -> FileNameJoin[{installDirectory, "CalcHEP", "calchep_3.9.2"}],
  "CalcHEPModel" -> {referenceDirectory, 2}, "CalcHEPAllowedParticles" -> {11, 22},
  "RunCalcHEPValidation" -> False, "CalcHEPPoints" -> 100000,
  "MadGraphDirectory" -> FileNameJoin[{installDirectory, "MadGraph"}],
  "MadGraphModel" -> "sm-full", "MadGraphAllowedParticles" -> {11, 22},
  "RunMadGraphValidation" -> False, "MadGraphPoints" -> 100000,
  "ReturnDetails" -> True
];
If[!AssociationQ[project] || !FileExistsQ[FileNameJoin[{outputDirectory, "process.cpp"}]],
  Print[Short[project, 4]]; Exit[1]];
Print[project["Directory"]];
