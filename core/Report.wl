(*==================================================================================================

  Report.wl

  Gabriel Braun, 2026

  - Export de macros, dados e CSV e conversao para LaTeX/pgfplots do relatorio.

==================================================================================================*)

(* Figuras em pgfplots (tema em reports/figstyle.tex); aqui so CONVERTE p/ LaTeX/pgfplots e
   EXPORTA macros, dados (.dat) e CSV. *)

BeginPackage["Report`"];

ToTeX::usage =
  "ToTeX[expr] RETORNA o LaTeX de display da expressao via TeXForm nativo. " <>
  "Use para as equacoes derivadas; para curvas use ToPgfplots.";

ToPgfplots::usage =
  "ToPgfplots[expr, var] CONVERTE uma expressao simbolica em 'var' para a sintaxe matematica do " <>
  "pgfplots (var -> x; Sqrt -> sqrt; Exp -> exp; ^ etc.). Para curvas: \\addplot{<string>}.";

ExportMacros::usage =
  "ExportMacros[path, assoc] EXPORTA um .tex com \\def\\<chave>{<valor>} por par da Association " <>
  "(valores = strings de ToPgfplots ou escalares); o relatorio faz \\input.";

ExportData::usage =
  "ExportData[path, data, header] EXPORTA uma tabela (whitespace, com header) para " <>
  "\\addplot table. data = lista de linhas; header = lista de nomes de coluna.";

ExportTable::usage =
  "ExportTable[path, data] EXPORTA um CSV (ex.: valores criticos de aceite).";

Begin["`Private`"];

(*
CONVERTE: (string LaTeX) a expressao em equacao de display via TeXForm nativo.
*)
ToTeX[expr_] := ToString[TeXForm[expr]];

ToPgfplots[expr_, var_] := Module[{e, s},
  (*
  CONVERTE: (string pgfplots) a expressao em 'var' para a sintaxe matematica do pgfplots.
  - via FortranForm, normalizando os nomes (var -> x, Sqrt -> sqrt, Exp -> exp, ...).
  *)
  e = expr /. var -> Symbol["Global`VARPGFX"];
  e = e /. Power[E, z_] :> Symbol["Global`EXPPGFX"][z];
  (* forca contexto Global no render para os marcadores sairem sem prefixo de contexto *)
  s = Block[{$Context = "Global`", $ContextPath = {"Global`", "System`"}},
    ToString[e, FortranForm]];
  s = StringReplace[s, {
    "**" -> "^", "Sqrt(" -> "sqrt(", "EXPPGFX(" -> "exp(", "Exp(" -> "exp(",
    "Tanh(" -> "tanh(", "Cosh(" -> "cosh(", "Sinh(" -> "sinh(",
    "Tan(" -> "tan(", "Sin(" -> "sin(", "Cos(" -> "cos(",
    "Log(" -> "log(", "Abs(" -> "abs(", "VARPGFX" -> "x"}];
  (* normaliza numeros com ponto final ("10." -> "10.0") que o pgfplots pode rejeitar *)
  StringReplace[s, RegularExpression["(?<=[0-9])\\.(?![0-9])"] -> ".0"]];

ExportMacros[path_, assoc_Association] := Module[{line},
  (*
  EXPORTA: (.tex) um \def\<chave>{<valor>} por par da Association, para \input no relatorio.
  - assoc: <|"nome" -> valor|>; valor String entra como esta, senao ToString[N[valor]].
  *)
  (* RETORNA: (string) a linha "\def\chave{valor}" de um unico par. *)
  line[key_, value_] :=
    "\\def\\" <> key <> "{" <> If[StringQ[value], value, ToString[N[value], InputForm]] <> "}";
  Export[path, StringRiffle[KeyValueMap[line, assoc], "\n"] <> "\n", "Text"]];

(*
EXPORTA: (tabela whitespace com header) os dados para \addplot table[x=.., y=..]{arquivo}.
*)
ExportData[path_, data_List, header_List] :=
  Export[path, Prepend[data, header], "Table"];

(*
EXPORTA: (CSV) a tabela de dados (ex.: valores criticos de aceite).
*)
ExportTable[path_, data_] := Export[path, data, "CSV"];

End[];
EndPackage[];
