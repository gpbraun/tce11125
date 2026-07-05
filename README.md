# TCE11125 — Análise de Estabilidade Linear Hidrodinâmica

Soluções dos seis trabalhos da disciplina, cada um com o código em **Wolfram Language** que resolve o
problema e um **relatório em LaTeX** que o documenta. Os temas percorrem a estabilidade de escoamentos
e sistemas dinâmicos, do comportamento linear e não-linear à distinção entre instabilidade convectiva
e absoluta.

| Homework                       | Tema                                                       | Relatório         |
| ------------------------------ | ---------------------------------------------------------- | ----------------- |
| `hw1-bifurcacao-subcritica/`   | Bifurcação subcrítica e estado de borda                    | `report/hw1.pdf`  |
| `hw2-modal-vs-naomodal/`       | Estabilidade modal × não-modal e crescimento transiente    | `report/hw2.pdf`  |
| `hw3-local-vs-global/`         | Instabilidade local × global (convectiva × absoluta)       | `report/hw3.pdf`  |
| `hw4-benard-marangoni/`        | Convecção de Bénard-Marangoni                              | `report/hw4.pdf`  |
| `hw5-couette-von-mises/`       | Estabilidade do escoamento de Couette (Orr-Sommerfeld)     | `report/hw5.pdf`  |
| `hw6-camada-mistura-absoluta/` | Estabilidade absoluta da camada de mistura                 | `report/hw6.pdf`  |

## Estrutura

```
core/           biblioteca de métodos numéricos em Wolfram Language
                (Chebyshev, autovalor, Galerkin, tiro, crescimento transiente, ...)
hwN-<tema>/
    src/        código que resolve o homework
    results/    dados, tabelas e macros gerados (consumidos pelo relatório)
    report/     fonte LaTeX (relatorio.tex) e o PDF compilado
reports/        classe LaTeX compartilhada, estilo das figuras e bibliografia
scripts/        utilitários
```

A biblioteca `core/` concentra os algoritmos numéricos, reusados pelos seis homeworks. Cada relatório
é autocontido: explica o problema, deduz o método e discute os resultados, citando apenas referências
publicadas.

## Pré-requisitos

- Mathematica (versão recente) com `wolframscript` no `PATH`.
- LaTeX com `latexmk` e `minted` (compilar com `-shell-escape`; requer `pygmentize` no `PATH`).

## Uso

```
make hw HW=hw4-benard-marangoni   # roda um homework: gera results/ (dados, figuras, macros)
make all                          # roda os seis
make reports                      # compila cada relatório em report/hwN.pdf
```

Os dados em `results/` já vêm versionados, de modo que `make reports` recompila os PDFs sem precisar
executar o código.

## Licença

Ver [`LICENSE`](LICENSE).
