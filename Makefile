WL := wolframscript
HW ?=

all:     ; $(WL) -file scripts/run_all.wls
hw:      ; $(WL) -file $(HW)/src/$(notdir $(HW)).wls
reports: ; @for d in hw*/report; do hw=$$(basename $$(dirname $$d) | cut -d- -f1); (cd $$d && TEXINPUTS=../../reports: latexmk -pdf -shell-escape -jobname=$$hw relatorio.tex); done
clean:   ; @find . \( -name '*.aux' -o -name '*.log' -o -name '*.fdb_latexmk' -o -name '*.fls' -o -name '*.out' -o -name '*.synctex.gz' -o -name '*.toc' -o -name '*.bcf' -o -name '*.bbl' -o -name '*.blg' -o -name '*.run.xml' \) -delete; find . -type d -name '_minted-*' -exec rm -rf {} + 2>/dev/null || true

.PHONY: all hw test reports clean
