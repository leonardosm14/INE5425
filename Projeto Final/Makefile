PY=python3
.PHONY: dados verificacao experimentos resultados relatorio zip
dados:
	cd src && $(PY) 01_disparidade.py && $(PY) 02_calibracao_estimador.py && $(PY) 03_analise_dados.py
verificacao:
	cd src && $(PY) 04_verificacao_validacao.py
experimentos:
	cd src && $(PY) 05_experimentos.py S1 S2 F
resultados:
	cd src && $(PY) 06_analise_resultados.py && $(PY) 07_tabelas_latex.py && $(PY) 08_modelos_entrega.py
relatorio:
	cd docs/relatorio && latexmk -pdf -interaction=nonstopmode main.tex
zip:
	cd .. && zip -r "Projeto_Final_INE5425_LeonardoMarques.zip" "Projeto Final" -x "*/__pycache__/*" "*/.git/*" "*.aux" "*.log" "*.fls" "*.fdb_latexmk" "*.out" "*.toc" "Projeto Final/ModelagemSimulacaoDeSistemas.pdf"
