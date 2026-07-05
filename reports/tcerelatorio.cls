%%==================================================================================================
%%
%%  tcerelatorio.cls
%%
%%==================================================================================================
\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{tcerelatorio}[2026/06/13 TCE11125 relatorios didaticos]
\LoadClass[11pt,a4paper]{scrartcl}

%%==================================================================================================
%%
%%  CONFIGURACAO BASE
%%
%%==================================================================================================

%%--------------------------------------------------------------------------------------------------
%%  GEOMETRIA, FONTES E IDIOMA
%%--------------------------------------------------------------------------------------------------
\RequirePackage[margin=2.5cm]{geometry}
\RequirePackage[T1]{fontenc}
\RequirePackage[utf8]{inputenc}
\RequirePackage[brazil]{babel}
\RequirePackage{lmodern}
\RequirePackage{microtype}

%%--------------------------------------------------------------------------------------------------
%%  LINKS
%%--------------------------------------------------------------------------------------------------
\RequirePackage{float}
\RequirePackage{hyperref}
\hypersetup{
  colorlinks,
  urlcolor=cyan,
  linkcolor=black,
  citecolor=blue,
  pdfauthor={Gabriel Braun},
}

%%--------------------------------------------------------------------------------------------------
%%  OPCOES KOMA-SCRIPT
%%--------------------------------------------------------------------------------------------------
\KOMAoptions{
  abstract=true,
  numbers=enddot,
}
\setkomafont{disposition}{\bfseries}
\setkomafont{publishers}{\itshape}

%%==================================================================================================
%%
%%  PACOTES
%%
%%==================================================================================================

%%--------------------------------------------------------------------------------------------------
%%  BIBLIOGRAFIA
%%--------------------------------------------------------------------------------------------------
\RequirePackage[style=numeric, sorting=none, url=false]{biblatex}

%%--------------------------------------------------------------------------------------------------
%%  MATEMATICA, TABELAS E FIGURAS
%%--------------------------------------------------------------------------------------------------
\RequirePackage{enumitem}
\RequirePackage{mathtools,amssymb}
\RequirePackage{siunitx}
\RequirePackage{booktabs}
\RequirePackage{graphicx}
\RequirePackage{xcolor}

%%--------------------------------------------------------------------------------------------------
%%  ESTILOS DE FIGURA (PGFPLOTS)
%%--------------------------------------------------------------------------------------------------
% Estilos compartilhados de cores, curvas e eixo.
% Resolve via TEXINPUTS=../../reports
\input{figstyle.tex}

%%==================================================================================================
%%
%%  AMBIENTES E ESTILOS
%%
%%==================================================================================================

%%--------------------------------------------------------------------------------------------------
%%  TEOREMAS E DEFINICOES
%%--------------------------------------------------------------------------------------------------
\RequirePackage{amsthm}
\theoremstyle{plain}
\newtheorem{teorema}{Teorema}
\newtheorem{proposicao}{Proposição}
\newtheorem{lema}{Lema}
\newtheorem{corolario}{Corolário}
\theoremstyle{definition}
\newtheorem{definicao}{Definição}
\newtheorem{problema}{Problema}

%%--------------------------------------------------------------------------------------------------
%%  BOX DO ENUNCIADO
%%--------------------------------------------------------------------------------------------------
\RequirePackage{framed}
\setlength{\FrameSep}{1em}
\colorlet{shadecolor}{black!8}
\AddToHook{env/problema/before}{\shaded}
\AddToHook{env/problema/after}{\endshaded}

%%--------------------------------------------------------------------------------------------------
%%  CONJUNTO VAZIO
%%--------------------------------------------------------------------------------------------------
\let\oldemptyset\emptyset
\let\emptyset\varnothing

%%--------------------------------------------------------------------------------------------------
%%  LEGENDAS
%%--------------------------------------------------------------------------------------------------
\RequirePackage{caption}
\captionsetup[figure]{font={footnotesize}, labelfont={footnotesize,bf}}
\captionsetup[table]{font={footnotesize}, labelfont={footnotesize,bf}}

%%--------------------------------------------------------------------------------------------------
%%  CODIGO WOLFRAM (MINTED)
%%--------------------------------------------------------------------------------------------------
\RequirePackage{minted}
% ignorelexererrors: o lexer 'mathematica' marca ' e \[...] como Token.Error (caixa vermelha).
% - Torna o token de erro texto normal; cobre 'wl' e o inline \wlinline.
\setminted{
  style=friendly,
  ignorelexererrors=true,
  fontsize=\footnotesize,
  breaklines=false,
  frame=lines,
  framesep=2mm,
  bgcolor=black!3,
  tabsize=2,
}

\newminted[wl]{mathematica}{}
\newmintinline[wlinline]{mathematica}{}

% Mantem cada bloco 'wl' inteiro numa mesma pagina.
\RequirePackage{etoolbox}
\BeforeBeginEnvironment{wl}{\par\addvspace{\medskipamount}\noindent
\begin{minipage}{\linewidth}}
  \AfterEndEnvironment{wl}{
\end{minipage}\par\addvspace{\medskipamount}}

%%==================================================================================================
%%
%%  NOTACAO
%%
%%==================================================================================================
\newcommand{\Ma}{\mathrm{Ma}}
\newcommand{\Ra}{\mathrm{Ra}}
\newcommand{\Rey}{\mathrm{Re}}
\newcommand{\Pra}{\mathrm{Pr}}
\providecommand{\D}{\mathrm{D}}
