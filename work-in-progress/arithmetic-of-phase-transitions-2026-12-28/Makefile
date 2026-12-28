NAME := Phase-Transitions
.PHONY: all check
all:
	mkdir -p .build
	latexmk -pdf -outdir=.build -interaction=nonstopmode -halt-on-error -file-line-error $(NAME).tex
	cp .build/$(NAME).pdf $(NAME).pdf
check: all
	! grep -E '(^!|undefined references|multiply defined|Overfull|Citation .* undefined)' .build/$(NAME).log
	pdfinfo $(NAME).pdf | grep -E 'Title|Author|Pages'
