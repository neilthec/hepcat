(* Generate the independently runnable SM five-point examples from process names and crossings.
   Run WolframKernel -script tests/SM-5-point/build-notebook.wl from any directory.
   The process list is used only while writing notebooks. No campaign results are read. *)
$CharacterEncoding = "UTF-8";
tests = DirectoryName[DirectoryName[$InputFileName]];
args = If[$ScriptCommandLine === {}, Drop[$CommandLine, First[FirstPosition[$CommandLine,"-script"]] + 1], Rest[$ScriptCommandLine]];
destination = Switch[args, {}, tests, {"--output-dir", _String}, ExpandFileName[Last[args]],
  _, Print["Usage: build-notebook.wl [--output-dir DIR]. For campaign snapshots use build-recorded-notebook.wl."]; Quit[1]];
If[!DirectoryQ[destination], CreateDirectory[destination, CreateIntermediateDirectories -> True]];
inventory = Import[FileNameJoin[{tests, "SM-5-point", "inventory.json"}], "RawJSON"];
families = inventory["Families"];
cases = Association[(#["ID"] -> #) & /@ inventory["Cases"]];
sm5NotebookSectorTitles = <|
  "PureHiggs" -> "Higgs amplitudes", "MassiveElectroweak" -> "Higgs and massive electroweak vectors",
  "ElectroweakPhoton" -> "Electroweak amplitudes with photons", "PureGluon" -> "Gluons",
  "TwoFermionHiggs" -> "Two fermions with Higgs bosons",
  "TwoFermionElectroweak" -> "Two fermions and electroweak bosons",
  "TwoFermionQCD" -> "Two fermions and QCD bosons",
  "FourFermionHiggs" -> "Four fermions with a Higgs boson",
  "FourFermionElectroweak" -> "Four fermions with a massive electroweak vector",
  "FourFermionPhoton" -> "Four fermions with a photon",
  "FourFermionGluon" -> "Four fermions with a gluon"|>;

sm5NotebookParticleToken[name_String] := StringReplace[name, {
  "A.+" -> "Aplus", "A.-" -> "Aminus", "G.+" -> "Gplus", "G.-" -> "Gminus",
  "+" -> "p", "-" -> "m", "." -> ""}];
sm5NotebookProcessName[particles_List] := StringJoin[sm5NotebookParticleToken /@ particles];

sm5NotebookText[text_] := Cell[text, "Text"];
sm5NotebookInput[text_, tag_] := Cell[text, "Input", CellTags -> tag];
sm5NotebookGroup[cells_] := Cell[CellGroupData[cells, Open]];
sm5NotebookSetup = sm5NotebookGroup[{
  Cell["Setup", "Section"],
  sm5NotebookInput["hepcatDirectory = ParentDirectory[NotebookDirectory[]];\n" <>
    "Get[FileNameJoin[{hepcatDirectory, \"source\", \"HEPCAT.wl\"}]]", "sm5-setup-load"],
  sm5NotebookInput["sm = ReadModel[FileNameJoin[{hepcatDirectory, \"models\"}], 1];\n" <>
    "smFactorization = ReadModel[FileNameJoin[{hepcatDirectory, \"models\"}], 2, \"MaximumMultiplicity\" -> 5];\n" <>
    "smFeynman = ReadModel[FileNameJoin[{hepcatDirectory, \"tests\", \"reference-models\", \"calchep\"}], 1];",
    "sm5-setup-models"],
  sm5NotebookInput["useStoredAmplitudes = False;", "sm5-setup-source"],
  sm5NotebookText["Set useStoredAmplitudes to True to test the amplitudes in model 2. Each selected formula is checked against its factorization channels and the independent Feynman amplitude. The family export runs CalcHEP and MadGraph in either mode."],
  sm5NotebookText["Model 1 supplies elementary SM interactions for the diagrams. Model 2 " <>
    "supplies complete four-point amplitudes for the five-point factorization channels. " <>
    "The Feynman calculation uses the separate SM Feynman-rule model. Change the paths below " <>
    "to match your installation. Independent numerical comparisons match the parameters " <>
    "and turn off widths in their private benchmark copies."],
  sm5NotebookInput[StringRiffle[{
    "spinasDirectory = FileNameJoin[{ParentDirectory[hepcatDirectory], \"spinas\"}];",
    "spinasOutputDirectory = FileNameJoin[{hepcatDirectory, \"tests\", \"results\", \"spinas-output\", \"SM-5-point\"}];",
    "calcHEPDirectory = FileNameJoin[{ParentDirectory[hepcatDirectory], \"CalcHEP\", \"calchep_3.9.2\"}];",
    "calcHEPModel = {FileNameJoin[{hepcatDirectory, \"tests\", \"reference-models\", \"calchep\"}], 1};",
    "madGraphDirectory = FileNameJoin[{ParentDirectory[hepcatDirectory], \"MadGraph\"}];",
    "madGraphModel = FileNameJoin[{hepcatDirectory, \"tests\", \"reference-models\", \"madgraph\", \"sm\"}];",
    "madGraphParameterRules = {\"lamWS\" -> 0};",
    "validationPoints = 100000;",
    "validationOptions = {",
    "  \"SPINASDirectory\" -> spinasDirectory,",
    "  \"Build\" -> True, \"RunExamples\" -> True, \"Overwrite\" -> True,",
    "  \"CalcHEPDirectory\" -> calcHEPDirectory, \"CalcHEPModel\" -> calcHEPModel,",
    "  \"CalcHEPPoints\" -> validationPoints, \"RunCalcHEPValidation\" -> True,",
    "  \"MadGraphDirectory\" -> madGraphDirectory, \"MadGraphModel\" -> madGraphModel,",
    "  \"MadGraphParameterRules\" -> madGraphParameterRules,",
    "  \"MadGraphPoints\" -> validationPoints, \"RunMadGraphValidation\" -> True,",
    "  \"ReturnDetails\" -> True};"}, "\n"], "sm5-setup-validation"],
  sm5NotebookText["Both reference programs retain the full SM. The lamWS setting selects " <>
    "diagonal quark flavor mixing to match the constructive model. The massive-quark " <>
    "reference models include their Higgs couplings. No electron/photon-only restriction is applied."]
}];

source[items_] := ToString[items, InputForm];
name[row_] := "sm5" <> sm5NotebookProcessName[row["Particles"]];
familyCells[family_] := Module[{entries, construction, exportName, export},
  entries = Lookup[cases, family["CaseIDs"]];
  construction = Flatten[Table[{
    Cell[StringRiffle[row["Particles"], ", "], "Subsubsection"],
    sm5NotebookInput[name[row] <> "Particles = " <> source[row["Particles"]] <> ";\n" <>
      name[row] <> "Amplitude = If[useStoredAmplitudes,\n" <>
      "  RetreiveAmplitude[" <> name[row] <> "Particles, smFactorization],\n" <>
      "  ConstructAmplitude[" <> name[row] <> "Particles, sm, smFactorization, \"FeynmanModel\" -> smFeynman]\n];\n" <>
      "If[useStoredAmplitudes,\n  Print[CheckAmplitudes[" <> name[row] <> "Amplitude,\n" <>
      "    FactorizationAmplitudeChannels[" <> name[row] <> "Particles, smFactorization], smFactorization,\n" <>
      "    \"FeynmanAmplitudes\" -> DiagramAmplitudes[CreateDiagrams[" <> name[row] <> "Particles, smFeynman]],\n" <>
      "    \"FeynmanModel\" -> smFeynman, \"Output\" -> \"Summary\"]]];\n" <>
      name[row] <> "Amplitude", "sm5-construction-" <> row["ID"]]
    }, {row, entries}], 1];
  exportName = family["ExportName"];
  export = name[family] <> "Export = WriteSPINASProcess[\n  FileNameJoin[{spinasOutputDirectory, " <>
    source[exportName] <> "}],\n  " <> source[family["Incoming"]] <> " -> " <> source[family["Outgoing"]] <>
    ",\n  {\n" <> StringRiffle[("    {" <> name[#] <> "Particles, " <> name[#] <> "Amplitude}") & /@ entries, ",\n"] <>
    "\n  }, sm, \"ProcessName\" -> " <> source["sm5" <> exportName] <> ", Sequence @@ validationOptions]";
  sm5NotebookGroup[Join[{
    Cell[StringRiffle[family["Particles"], ", "], "Subsection", CellTags -> "sm5-family-" <> family["ID"]],
    sm5NotebookText["Physical export: " <> StringRiffle[family["Incoming"], ", "] <> " -> " <>
      StringRiffle[family["Outgoing"], ", "] <> ". Evaluate the amplitudes before the family export."]},
    construction, {sm5NotebookInput[export, "sm5-export-" <> family["ID"]]}]]
];
sm5NotebookTrimSyntaxWhitespace[text_String] := Module[
  {markers, strings, whitespace, outside, quoted = False, escapedThrough = 0,
   stringStart = 1, position, stringIndex = 1, starts, ends},
  markers = StringPosition[text, "\"" | "\\", Overlaps -> False];
  strings = Flatten[Last[Reap[
    Do[
      position = marker[[1]];
      If[position <= escapedThrough, Continue[]];
      If[StringTake[text, marker] === "\"",
        If[quoted, Sow[{stringStart, position}]; quoted = False,
          stringStart = position; quoted = True],
        If[quoted, escapedThrough = position + 1]],
      {marker, markers}];
    If[quoted, Sow[{stringStart, StringLength[text]}]]]], 1];
  whitespace = StringPosition[text, RegularExpression["(?m)[ \\t]+$"], Overlaps -> False];
  outside = Select[whitespace, Function[span,
    While[stringIndex <= Length[strings] && strings[[stringIndex, 2]] < span[[1]], stringIndex++];
    stringIndex > Length[strings] || span[[2]] < strings[[stringIndex, 1]]]];
  If[outside === {}, Return[text]];
  starts = Prepend[(Last /@ outside) + 1, 1];
  ends = Append[(First /@ outside) - 1, StringLength[text]];
  StringJoin[MapThread[If[#1 <= #2, StringTake[text, {#1, #2}], ""] &, {starts, ends}]]
];

write[name_, cells_] := Module[{path=FileNameJoin[{destination, name}], document},
  document=Notebook[cells, WindowTitle -> "SM Five-Point Construction and Validation", StyleDefinitions -> "Default.nb"];
  Put[document, path];
  Export[path, sm5NotebookTrimSyntaxWhitespace[Import[path, "Text"]], "Text"]
];
base = "SM-5-point-construction";
sections = GroupBy[families, #["Sector"] &];
links = KeyValueMap[Function[{sector, group}, Module[{title, filename},
  title = sm5NotebookSectorTitles[sector];
  filename = base <> "-" <> sector <> ".nb";
  write[filename, {Cell[title, "Title"], sm5NotebookSetup, sm5NotebookGroup[Prepend[
    familyCells /@ group, Cell["Processes", "Section"]]]}];
  Cell[TextData[{ButtonBox[title, BaseStyle -> "Hyperlink", ButtonData -> {filename, None}],
    " (" <> ToString[Length[group]] <> " families)"}], "Text"]
]], sections];
write[base <> ".nb", Join[{Cell["SM Five-Point Construction and Validation", "Title"],
  sm5NotebookText["Each sector notebook runs independently. Evaluate its setup, then the desired amplitude and its numerical export. The tables are produced by the calculation."],
  sm5NotebookText["The sectors cover " <> ToString[Length[cases]] <> " particle and helicity choices in " <>
    ToString[Length[families]] <> " export families. To read a complete stored expression directly, use RetreiveAmplitude[particles, smFactorization] after loading the models."],
  sm5NotebookSetup, Cell["Sector notebooks", "Section"]}, links]];
Print["Wrote ", Length[sections], " sectors, ", Length[cases], " cases and ", Length[families], " families."];
