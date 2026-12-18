"""
Trabalho EQM2118 - Ensaios de cisalhamento simples cíclico (CDSS)

Este arquivo reúne, em passos numerados, todo o código do trabalho: da leitura
das 11 planilhas até a curva de resistência e o CSR em N = 15 ciclos. Cada passo
tem um cabeçalho de quatro partes: problema de dados, técnica, por que essa
técnica e resultado.

MAPA DOS PASSOS
  Preparação (leitura dos dados) ........ Passos  0 a  4
  Etapa 1 - Tratamento de dados ......... Passos  5 a  9
      (duplicatas, valores ausentes, correção de erros)
  Etapa 2 - Análise exploratória ........ Passos 10 a 14
      (histogramas, boxplots e outliers)
  Etapa 3 - Ciclo de ruptura ............ Passos 15 a 17
      (contagem de ciclos pelo tempo e comparação de critérios)
  Etapa 4 - Log e correlações ........... Passos 18 a 21
      (e_c, transformação logarítmica, Pearson, Spearman e Kendall)
  Etapa 5 - Curva de resistência ........ Passos 22 e 23
      (interpolação cúbica monotônica PCHIP, CSR em N = 15 e sua incerteza)
  Conclusões ............................ no final do arquivo

GLOSSÁRIO (cada termo como variável de dados)
  ensaio . unidade de observação: uma amostra de solo (corpo de prova) submetida a
           um carregamento repetido até romper (11 no total)
  CP, GC, REV  partes do nome do ensaio, como em "CP 05 - GC 95% - REV": CP nn =
           série de ensaios com o mesmo CSR (01, 02, 05 e 06); GC = compactação;
           REV = ensaio refeito. Os dois REV do CP 05 usaram amostra de 5 cm de
           diâmetro (os demais, 7,15 cm); por isso não são réplicas exatas
  N ...... número de ciclos (repetições do carregamento) até a ruptura; variável-
           resposta: quanto menor, mais fraca a amostra
  ruptura  instante em que o critério adotado indica perda de resistência (Passo 16)
  CSR .... intensidade do carregamento (adimensional): tensão cisalhante cíclica
           dividida pela tensão vertical inicial; quanto maior, mais forte o
           "vai e vem". É imposta pelo experimento (4 níveis: CP 01, 02, 05 e 06;
           3 deles usados no ajuste)
  CSR(15)  valor do CSR para N = 15 ciclos (referência da área), obtido por
           interpolação: o resultado de referência do trabalho
  τ ...... tensão cisalhante (kPa): força horizontal / área da amostra
  σ'v .... tensão vertical efetiva (kPa); σ'v0 é o seu valor no início do ensaio
  poropressão  pressão da água nos vazios do solo (kPa); "induzida" = aumento
           causado pelo carregamento
  ru ..... razão de poropressão (0 a ~1): fração da tensão vertical que passou a
           ser suportada pela água; perto de 1, a amostra perdeu resistência
  γ ...... deformação cisalhante (%): deslocamento horizontal / altura da amostra
  γDA .... γ em dupla amplitude (%): variação total de γ entre um pico e o vale
           seguinte (meio-ciclo). Nas saídas impressas aparece como gDA
  deformação axial  encurtamento vertical relativo da amostra (adimensional)
  GC ..... grau de compactação (%): densidade de moldagem relativa a um máximo de
           referência; variável de projeto com 2 níveis (85% e 95%). Nas
           correlações usa-se o valor medido (por exemplo, 85,07%)
  consolidação  compressão inicial da amostra sob carga vertical, antes do
           cisalhamento; recalque = encurtamento vertical nessa fase (mm);
           H0 = altura inicial (mm); e0 = índice de vazios de moldagem
  e_c .... índice de vazios após a consolidação (adimensional): razão entre o
           volume de vazios e o volume de sólidos (pode ser maior que 1); menor
           = amostra mais densa
  contador do laboratório  colunas "Horizontal cycles" e "Número de Ciclos": avançam
           por linha do arquivo, e não por tempo (ver Passo 15)

DECISÕES ADOTADAS (cada uma é justificada no passo indicado)
  - Adota-se ru >= 0,95 como critério de ruptura principal porque ru = 1,0 só é
    atingido em 1 dos 11 ensaios; γDA >= 7,5% serve como sensibilidade (Passo 16).
  - Adota-se N contado pelo tempo porque o contador do laboratório avança por
    linha do arquivo, e não por tempo (Passo 15).
  - Mantêm-se as linhas quase repetidas (0,002 s) porque não são duplicatas
    exatas e não afetam N, que é contado pelo tempo (Passos 6, 15 e 16).
  - Adota-se 0 para a poropressão ausente no instante inicial porque ainda não há
    carregamento (Passo 7).
  - Adota-se a altura de 16,90 mm para o CP 02 - GC 95% (registrada como 1,69 mm)
    e reescalam-se as suas deformações, porque a vírgula estava deslocada
    (Passos 5 e 8).
  - Entram nas análises os 11 ensaios, inclusive os 3 REV (ensaios refeitos), para
    não descartar dados: excluí-los muda o CSR(15) em menos de 1% (Passo 22). Os
    CP 06 ficam fora do ajuste CSR x N porque rompem em poucos ciclos, sem picos
    válidos para medir o CSR (Passo 17).
  - Adota-se o índice de vazios e_c como medida de densidade porque é calculado
    diretamente dos dados de cada ensaio, sem parâmetros externos; o recalque é
    última - primeira leitura, a convenção do laboratório (Passo 18).
  - Tratam-se GC 85/95 e REV como réplicas de cada nível de CSR porque a densidade
    não mostrou efeito detectável sobre N (Passos 21 e 22).

LIMITAÇÕES
  - Só 9 ensaios em 3 níveis de CSR (os CP 06 ficam fora do ajuste).
  - O intervalo do CSR(15) mostra só a variação entre ensaios repetidos, não erros
    sistemáticos do equipamento (Passo 23).
  - A altura no início do cisalhamento gravada pelo laboratório não segue sempre a
    mesma convenção (Passo 19); ela não foi alterada.
  - Os ensaios repetidos (REV) foram incluídos nas médias (excluí-los muda o CSR(15)
    em menos de 1%); os dois REV do CP 05 usaram amostra de 5 cm de diâmetro,
    então não são réplicas exatas.
  - Com 9 ensaios, a falta de correlação com a densidade significa "não detectada",
    e não "inexistente" (Passo 21).

PARÂMETROS QUE PODEM SER AJUSTADOS
  PASTA_DADOS (Passo 0); T_CICLO, DELTA_GAMA, DELTA_TAU, N_MIN_PICOS (Passo 15);
  LIM_RU, LIM_GDA (Passo 16); ENSAIOS_FORA_DO_AJUSTE (Passo 17);
  N_REFERENCIA (Passo 22).

BIBLIOTECAS (instalar uma vez no terminal, dentro da pasta do trabalho)
    python -m pip install -r requirements.txt     (versões usadas: ver requirements.txt)
  - pandas: lê e manipula tabelas (instala também o numpy, de cálculo numérico)
  - openpyxl: permite ao pandas ler arquivos .xlsx
  - matplotlib: faz os gráficos (histogramas, boxplots, curvas)
  - scipy: interpolação cúbica monotônica (PCHIP) da Etapa 5

COMO USAR
  1. Deixe na mesma pasta este arquivo, o requirements.txt e a pasta
     "DSS CÍCLICO - Raw data" com as 11 planilhas .xlsx (a pasta "figuras" é criada
     sozinha ao lado do arquivo):
         pasta_do_trabalho/
             trabalho_EQM2118.py
             requirements.txt
             DSS CÍCLICO - Raw data/      (as 11 planilhas .xlsx)
  2. Instale as bibliotecas (acima) e execute o arquivo inteiro
     (python trabalho_EQM2118.py) ou passo a passo, pelas marcas "# %%" (VS Code ou
     Spyder). Funciona a partir de qualquer pasta de trabalho.
  3. Rodando no terminal, cada gráfico abre numa janela e o programa só continua
     quando ela é fechada; as figuras também ficam salvas na pasta "figuras".
     As planilhas originais só são lidas, nunca alteradas.
"""

# %% ==========================================================================
# PREPARAÇÃO - PASSO 0 - FERRAMENTAS E CAMINHOS
# -----------------------------------------------------------------------------
# Problema de dados: É preciso localizar as 11 planilhas, em qualquer
#   computador, e deixar prontas as bibliotecas e a pasta das figuras.
# Técnica: Importação das bibliotecas; caminho da pasta de dados (PASTA_DADOS)
#   montado a partir da pasta do próprio arquivo; listagem dos .xlsx sem abri-
#   los.
# Por que essa técnica: Um caminho relativo ao arquivo funciona em qualquer
#   computador, sem editar o código; listar antes de ler confirma que os
#   arquivos existem.
# Resultado: Lista com as 11 planilhas. Elas só são lidas, nunca alteradas.
# =============================================================================
import re
from itertools import permutations, product
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

# Pasta do próprio arquivo: as planilhas e as figuras ficam ao lado dele, qualquer que seja
# a pasta de onde o programa é executado. (Em execução célula a célula, sem __file__,
# usa-se a pasta de trabalho atual.)
try:
    PASTA_BASE = Path(__file__).resolve().parent
except NameError:
    PASTA_BASE = Path.cwd()

# >>> Para usar outra pasta de planilhas, troque a linha abaixo <<<
PASTA_DADOS = PASTA_BASE / "DSS CÍCLICO - Raw data"

PASTA_FIGURAS = PASTA_BASE / "figuras"   # onde os gráficos são salvos
PASTA_FIGURAS.mkdir(exist_ok=True)

# Os nomes de colunas das tabelas não têm acento (são chaves usadas no código);
# ao exibir, mostrar() troca por rótulos acentuados e com unidade.
PALAVRAS = {"area": "área", "implicita": "implícita", "tensao": "tensão", "numero": "número",
            "numeros": "números", "maximo": "máximo", "minimo": "mínimo", "max": "máx.",
            "razao": "razão", "residuo": "resíduo", "combinacoes": "combinações",
            "validas": "válidas", "padrao": "padrão", "nivel": "nível", "diferenca": "diferença",
            "media": "média", "laboratorio": "laboratório", "potencia": "potência",
            "comparacao": "comparação", "criterio": "critério", "so": "só", "R2": "R²"}
ROTULOS_EXATOS = {"ciclo horizontal max": "Horizontal cycles, máx. (contador do lab.)",
                  "numero de ciclos max": "Número de Ciclos, máx. (contador do lab.)",
                  "H0 - (a)": "H0 - (a) (mm)", "H0 - (b)": "H0 - (b) (mm)"}
PREFIXOS = {"poro:": "poropressão:", "gama:": "deformação:", "tau:": "tensão:"}


def rotulo_exibicao(nome):
    """Rótulo acentuado de uma coluna (só para exibir)."""
    if not isinstance(nome, str):
        return nome
    if nome in ROTULOS_EXATOS:
        return ROTULOS_EXATOS[nome]
    for curto, longo in PREFIXOS.items():
        if nome.startswith(curto):
            nome = longo + nome[len(curto):]
    nome = nome.replace(": ciclos", ": ciclos (contador do lab.)")
    return re.sub(r"\b\w+\b", lambda m: PALAVRAS.get(m.group(0), m.group(0)), nome)


def mostrar(tabela, **opcoes):
    """Imprime a tabela com os nomes das colunas acentuados."""
    print(tabela.rename(columns=rotulo_exibicao).to_string(**opcoes))

def nome_curto(arquivo):
    """Nome curto do ensaio a partir do nome da planilha. O nome é 'DSS CÍCLICO - <registro> - CP 01 - GC 85 - EDIT':
    fica o trecho depois do 2º ' - ' (tira o prefixo, com o número de registro) e sem o sufixo ' - EDIT'."""
    return " - ".join(Path(arquivo).stem.split(" - ")[2:]).replace(" - EDIT", "")


arquivos = sorted(PASTA_DADOS.glob("*.xlsx"))
if not arquivos:
    raise FileNotFoundError(f"Nenhuma planilha .xlsx em: {PASTA_DADOS}\n"
                            "Coloque a pasta \"DSS CÍCLICO - Raw data\" ao lado deste arquivo.")
print(f"{len(arquivos)} planilhas encontradas (nomes curtos dos ensaios):\n")
for a in arquivos:
    print(" -", nome_curto(a))


# %% ==========================================================================
# PREPARAÇÃO - PASSO 1 - CONHECENDO UMA PLANILHA (CP 01 - GC 85)
# -----------------------------------------------------------------------------
# Problema de dados: A estrutura das planilhas é desconhecida: cada arquivo tem
#   várias abas, algumas só de apresentação.
# Técnica: Leitura de todas as abas de um arquivo (pandas.read_excel) sem usar
#   linha de título (header=None), guardadas em um dicionário.
# Por que essa técnica: Ler o conteúdo como está evita que o pandas interprete
#   mal cabeçalhos e células de formatação; um arquivo só é mais fácil de
#   inspecionar que 11.
# Resultado: Nome e dimensões das 5 abas: Dados (ficha do ensaio), Consol e
#   Cisalham (resumos de cada fase), DataCons e DataCis (dado bruto da
#   consolidação e do cisalhamento cíclico, este com cerca de 7 mil linhas).
# =============================================================================
caminho = arquivos[0]       # 1º arquivo da pasta de dados, em ordem alfabética (CP 01 - GC 85)

abas = pd.read_excel(caminho, sheet_name=None, header=None)

print(f"Arquivo: {nome_curto(caminho)}\n")
for nome, tabela in abas.items():
    linhas, colunas = tabela.shape
    print(f"Aba {nome!r}: {linhas} linhas x {colunas} colunas")


# %% ==========================================================================
# PREPARAÇÃO - PASSO 2 - PRIMEIRAS LINHAS DO DADO BRUTO DO ENSAIO CÍCLICO
# -----------------------------------------------------------------------------
# Problema de dados: Descobrir como o dado bruto do ensaio cíclico está
#   organizado.
# Técnica: Inspeção das primeiras e das últimas linhas da aba (head e tail).
# Por que essa técnica: O começo e o fim da tabela revelam o cabeçalho, colunas
#   auxiliares e como o registro termina.
# Resultado: A 1ª linha é o título das colunas; há 13 colunas de medição, uma
#   vazia e uma com dados soltos da amostra (altura e área).
# =============================================================================
pd.set_option("display.width", 250)        # evita quebrar a tabela em várias linhas
pd.set_option("display.max_columns", None)  # mostra todas as colunas

dados_cis = abas["CP1DataCis"]

print("Primeiras linhas:")
print(dados_cis.head(8))
print("\nÚltimas linhas:")
print(dados_cis.tail(3))


# %% ==========================================================================
# PREPARAÇÃO - PASSO 3 - ARRUMANDO A TABELA DO ENSAIO CÍCLICO
# -----------------------------------------------------------------------------
# Problema de dados: A tabela mistura medições com atributos da amostra, tem o
#   título na 1ª linha de dados e as colunas são lidas como texto.
# Técnica: Altura e área extraídas para variáveis; remoção da coluna vazia e da
#   de atributos; 1ª linha promovida a nomes de colunas; inferência dos tipos.
# Por que essa técnica: Separa medição de atributo e deixa uma tabela
#   organizada (uma linha por instante, uma coluna por variável) e numérica.
# Resultado: Tabela de 7263 linhas e 13 colunas numéricas; para este ensaio,
#   altura de 16,17 mm e área de 4015 mm².
# =============================================================================
# a) dados da amostra (coluna 14)
coluna_meta = dados_cis[14].dropna().tolist()
# a lista alterna: título, valor, título, valor...
meta = dict(zip(coluna_meta[0::2], coluna_meta[1::2]))
altura_inicial = meta["Altura no início do cisalhamento"]
area_amostra = meta["Área da amostra"]
print("Altura no início do cisalhamento (mm):", altura_inicial)
print("Área da amostra (mm²):", area_amostra)

# b) remove as colunas 13 e 14
cis = dados_cis.drop(columns=[13, 14])

# c) a primeira linha vira o nome das colunas
cis.columns = cis.iloc[0]
cis = cis.iloc[1:].reset_index(drop=True)

# d) reconhece os tipos (números deixam de ser "texto")
cis = cis.infer_objects()

print(f"\nTabela arrumada: {cis.shape[0]} linhas x {cis.shape[1]} colunas\n")
print(cis.dtypes)
print()
print(cis.head(3))


# %% ==========================================================================
# PREPARAÇÃO - PASSO 4 - LENDO OS 11 ENSAIOS COM UM LAÇO (for)
# -----------------------------------------------------------------------------
# Problema de dados: A leitura precisa se repetir para 11 planilhas, mas o nome
#   da aba muda (CP1DataCis, CP2DataCis...) e os CP 06 têm colunas de anotações
#   extras.
# Técnica: Função reutilizável ler_ensaio() chamada por um laço for; a aba é
#   achada pelo sufixo "DataCis" e só as 13 colunas de medição são mantidas.
# Por que essa técnica: Evita copiar o código 11 vezes e trata as diferenças de
#   estrutura em um só lugar. Os 3 REV (ensaios refeitos) são lidos como os
#   demais e entram nas análises; o Passo 22 mostra que excluí-los muda o
#   CSR(15) em menos de 1%.
# Resultado: Dicionário `ensaios` (uma tabela por ensaio) e resumo com altura e
#   área. Dois valores se destacam: altura de 1,69 mm no CP 02 - GC 95% e área
#   de 1964 mm² nos CP 05 REV.
# =============================================================================
N_COLUNAS_MEDIDAS = 13  # as 13 primeiras colunas são as medições do ensaio


def ler_ensaio(caminho):
    """Lê um ensaio e devolve (tabela, altura, área, n_colunas_ignoradas)."""
    with pd.ExcelFile(caminho) as xls:          # "with" fecha o arquivo ao terminar a leitura
        aba = [n for n in xls.sheet_names if n.strip().endswith("DataCis")][0]
        bruto = xls.parse(aba, header=None)

    # altura e área da amostra (coluna 14: título, valor, título, valor)
    lista = bruto[14].dropna().tolist()
    meta = dict(zip(lista[0::2], lista[1::2]))

    # fica só com as colunas de medição e usa a 1ª linha como título
    tabela = bruto.iloc[:, :N_COLUNAS_MEDIDAS]
    tabela.columns = tabela.iloc[0]
    tabela = tabela.iloc[1:].reset_index(drop=True).infer_objects()

    ignoradas = bruto.shape[1] - N_COLUNAS_MEDIDAS
    return (tabela, meta["Altura no início do cisalhamento"],
            meta["Área da amostra"], ignoradas)


ensaios = {}
resumo = []
for arquivo in arquivos:
    # nome curto: tira o prefixo e o sufixo repetidos em todos os arquivos
    nome = nome_curto(arquivo)
    tabela, altura, area, ignoradas = ler_ensaio(arquivo)
    ensaios[nome] = tabela
    resumo.append({"ensaio": nome, "linhas": len(tabela), "colunas": tabela.shape[1],
                   "colunas_ignoradas": ignoradas, "altura (mm)": altura,
                   "area (mm2)": area})

resumo = pd.DataFrame(resumo)
print("Resumo dos 11 ensaios lidos (altura e área da amostra):\n")
mostrar(resumo, index=False)
atipicos_altura = resumo.loc[resumo["altura (mm)"] < 5, "ensaio"].tolist()
atipicos_area = resumo.loc[resumo["area (mm2)"] < 3000, "ensaio"].tolist()
print(f"\nInterpretação: {len(resumo)} ensaios lidos. Altura muito menor que a dos demais em: "
      f"{atipicos_altura}; área menor que a dos demais em: {atipicos_area}.")


# %% ==========================================================================
# ETAPA 1 - PASSO 5 - ALTURA ATÍPICA E CONFERÊNCIA DA ÁREA
# -----------------------------------------------------------------------------
# Problema de dados: Dois valores atípicos: altura de 1,69 mm no CP 02 - GC 95%
#   (as demais ficam entre 15 e 17 mm) e área de 1964 mm² nos CP 05 REV (as
#   demais, cerca de 4016).
# Técnica: Altura: vírgula deslocada, corrigida pelo fator 10 (16,90 mm) com o
#   valor original mantido. Área: checagem de consistência, área implícita =
#   força / tensão.
# Por que essa técnica: Só se corrige com evidência nos próprios dados: aqui,
#   H0 - recalque = 16,90 mm (Passo 19) e deformações cerca de 10 vezes maiores
#   (Passo 8). A área anotada é aceita se coincide com a obtida das medidas.
# Resultado: A área implícita coincide com a anotada nos 11 ensaios (os CP 05
#   REV têm amostra menor); a altura do CP 02 - GC 95% passa a 16,90 mm, a que
#   gera γ no Passo 15.
# =============================================================================
# a) altura corrigida
resumo["altura corrigida (mm)"] = resumo["altura (mm)"]
erro = resumo["ensaio"] == "CP 02 - GC 95%"
resumo.loc[erro, "altura corrigida (mm)"] = resumo.loc[erro, "altura (mm)"] * 10
print("Altura gravada e altura corrigida (mm):\n")
mostrar(resumo[["ensaio", "altura (mm)", "altura corrigida (mm)"]], index=False)

# b) área implícita (mm²) = força horizontal (kN) * 1e6 / tensão cisalhante (kPa)
#    usa só linhas com tensão relevante (> 5 kPa) para evitar dividir por ~0
implicita = []
for nome, t in ensaios.items():
    usar = t["Tensão Cisalhante (kPa)"].abs() > 5
    area_impl = (t.loc[usar, "Horizontal Load (kN)"] * 1e6
                 / t.loc[usar, "Tensão Cisalhante (kPa)"]).abs().median()
    implicita.append(area_impl)
resumo["area implicita (mm2)"] = implicita

# c) carga vertical inicial e tensão vertical efetiva inicial
resumo["carga vertical inicial (kN)"] = [t["Vertical Load (kN)"].iloc[0] for t in ensaios.values()]
resumo["tensao vert. efetiva inicial (kPa)"] = [t["Tensão Vertical Efetiva (kPa)"].iloc[0]
                                                 for t in ensaios.values()]
print("\nÁrea anotada x área implícita (mm²), carga vertical e tensão vertical efetiva iniciais:\n")
mostrar(resumo[["ensaio", "area (mm2)", "area implicita (mm2)", "carga vertical inicial (kN)",
              "tensao vert. efetiva inicial (kPa)"]].round(1), index=False)
dif_area = (resumo["area implicita (mm2)"] / resumo["area (mm2)"] - 1).abs().max()
diametro_cm = 2 * np.sqrt(resumo["area (mm2)"] / np.pi) / 10   # diâmetro equivalente da amostra
print(f"\nDiâmetro equivalente da amostra (cm): {sorted(set(diametro_cm.round(2)))}")
print(f"\nInterpretação: a área implícita difere da anotada em no máximo {100 * dif_area:.3f}%; "
      + ("as áreas anotadas são consistentes com as medidas." if dif_area < 0.01
         else "ATENÇÃO: há áreas anotadas inconsistentes com as medidas."))


# %% ==========================================================================
# ETAPA 1 - PASSO 6 - AUSENTES, DUPLICADAS E LINHAS QUASE REPETIDAS
# -----------------------------------------------------------------------------
# Problema de dados: Descobrir se há valores ausentes e registros duplicados. O
#   equipamento grava a cada 0,2 s, mas cerca de 1 linha em 6 é "quase
#   repetida": separada da anterior por só 0,002 s.
# Técnica: Contagem de células vazias, linhas totalmente iguais, tempos
#   repetidos e linhas quase repetidas, em todas as abas dos 11 arquivos. As
#   quase repetidas são mantidas; nada é removido.
# Por que essa técnica: Não são duplicatas: o tempo difere e, na grande
#   maioria, as medidas também (leituras reais). Mantê-las não afeta os
#   resultados: N é contado pelo tempo (Passo 15) e o Passo 16 confere que
#   removê-las não muda N.
# Resultado: Nenhuma duplicata exata nem tempo repetido; nada foi removido. Um
#   único valor ausente por ensaio (poropressão do instante inicial). As linhas
#   quase repetidas são 16 a 17% das linhas.
# =============================================================================
# a) ausentes por coluna
ausentes = pd.DataFrame({nome: t.isna().sum() for nome, t in ensaios.items()}).T
ausentes = ausentes.loc[:, ausentes.sum() > 0]
print("a) Valores ausentes (só as colunas com algum ausente):\n")
mostrar(ausentes)

# b) e c) duplicadas
duplicadas = pd.DataFrame({
    "linhas": {nome: len(t) for nome, t in ensaios.items()},
    "linhas totalmente iguais": {nome: int(t.duplicated().sum()) for nome, t in ensaios.items()},
    "tempo (s) repetido": {nome: int(t["Tempo (s)"].duplicated().sum()) for nome, t in ensaios.items()},
})
print("\nb) e c) Duplicadas:\n")
mostrar(duplicadas)

# d) busca de linhas duplicadas em TODAS as abas de TODAS as planilhas
#    (ignora linhas e colunas totalmente vazias)
total_dup_abas = 0
for arquivo in arquivos:
    for aba, tabela_aba in pd.read_excel(arquivo, sheet_name=None, header=None).items():
        tabela_aba = tabela_aba.dropna(how="all").dropna(axis=1, how="all")
        total_dup_abas += int(tabela_aba.duplicated().sum())
print(f"\nd) Linhas duplicadas em todas as abas dos 11 arquivos: {total_dup_abas}")
# e) linhas quase repetidas: separadas da anterior por menos de 0,05 s (mantidas)
colunas_medidas = [c for c in ensaios["CP 01 - GC 85"].columns
                   if c not in ("Tempo (s)", "Tempo desde o Início do ensaio", "Número de Ciclos",
                                "Horizontal cycles")]
quase = {}
for nome, t in ensaios.items():
    repetida = t["Tempo (s)"].diff() < 0.05
    medidas_iguais = t[colunas_medidas].diff().abs().sum(axis=1) == 0
    quase[nome] = {"linhas": len(t), "linhas quase repetidas": int(repetida.sum()),
                   "% das linhas": round(100 * repetida.mean(), 1),
                   "com medidas iguais às da anterior": int((repetida & medidas_iguais).sum())}
quase = pd.DataFrame.from_dict(quase, orient="index")
print("\ne) Linhas quase repetidas (separadas da anterior por menos de 0,05 s), mantidas:\n")
mostrar(quase)
total_duplicadas = (int(duplicadas[["linhas totalmente iguais", "tempo (s) repetido"]].sum().sum())
                    + total_dup_abas)
print(f"\nInterpretação: {int(ausentes.sum().sum())} valores ausentes no total (coluna: "
      f"{', '.join(ausentes.columns)}) e {total_duplicadas} registros duplicados em todo o conjunto. "
      f"As linhas quase repetidas ({quase['% das linhas'].min():.0f} a {quase['% das linhas'].max():.0f}% "
      "das linhas) são mantidas: não são duplicatas exatas e não afetam N, que é contado pelo tempo.")


# %% ==========================================================================
# ETAPA 1 - PASSO 7 - PREENCHENDO O VALOR AUSENTE
# -----------------------------------------------------------------------------
# Problema de dados: Cada ensaio tem um valor ausente: a poropressão induzida
#   da 1ª linha.
# Técnica: Imputação por valor determinado pelo contexto: 0, só na 1ª linha.
#   Ausentes em outras linhas seriam mantidos e avisados.
# Por que essa técnica: A poropressão induzida é o aumento causado pelo
#   carregamento, que no instante inicial ainda é nulo (γ e a deformação axial
#   também valem 0 ali). Média ou interpolação inventariam um valor.
# Resultado: Nenhum valor ausente restante em nenhum ensaio. A poropressão
#   preenchida entra nas análises dos Passos 12 e 13.
# =============================================================================
COLUNA_PORO = "Poropressão Induzida (kPa)"

print("Valores ausentes por ensaio, antes e depois do preenchimento:\n")
for nome, t in ensaios.items():
    antes = int(t[COLUNA_PORO].isna().sum())
    if pd.isna(t.loc[0, COLUNA_PORO]):
        t.loc[0, COLUNA_PORO] = 0.0
    depois = int(t[COLUNA_PORO].isna().sum())
    aviso = "  <-- ATENÇÃO: ausente fora da 1ª linha" if depois > 0 else ""
    print(f"{nome:22s} ausentes antes: {antes} | depois: {depois}{aviso}")
restantes = sum(int(tab[COLUNA_PORO].isna().sum()) for tab in ensaios.values())
print(f"\nInterpretação: {restantes} valores ausentes restantes nos {len(ensaios)} ensaios.")


# %% ==========================================================================
# ETAPA 1 - PASSO 8 - DEFORMAÇÕES DO CP 02 - GC 95%
# -----------------------------------------------------------------------------
# Problema de dados: As deformações desse ensaio foram calculadas pelo
#   equipamento com a altura errada (1,69 mm), ficando cerca de 10 vezes
#   maiores (γ chega a ~843%).
# Técnica: Reescala por fator (altura errada / altura certa = 0,1) em γ e na
#   deformação axial, seguida de checagem: altura implícita = deslocamento /
#   deformação.
# Por que essa técnica: Deformação = deslocamento / altura, então trocar a
#   altura é uma transformação exata, sem estimar nada; a checagem compara o
#   resultado com a altura corrigida.
# Resultado: O máximo de γ cai para ~84%, na faixa dos demais ensaios; a altura
#   implícita (~16,7 mm) confirma a correção (diferença de cerca de 1%). As
#   deformações reescaladas entram nos Passos 12 a 14; do Passo 15 em diante, γ
#   vem da altura corrigida.
# =============================================================================
ENSAIO_ERRO = "CP 02 - GC 95%"
linha_resumo = resumo.set_index("ensaio").loc[ENSAIO_ERRO]
fator = linha_resumo["altura (mm)"] / linha_resumo["altura corrigida (mm)"]
colunas_def = ["Deformação Cisalhante (%)", "Deformação Axial"]

t = ensaios[ENSAIO_ERRO]
print(f"Fator de correção (altura errada / altura certa): {fator:.4f}")
for col in colunas_def:
    antes = t[col].abs().max()
    t[col] = t[col] * fator
    print(f"{col}: valor máximo em módulo {antes:.4g} -> {t[col].abs().max():.4g}")

# conferência: altura implícita = deslocamento / deformação
desloc_h = t["Horizontal Displacement (mm)"]
usar = t["Deformação Cisalhante (%)"].abs() > 1
altura_impl = (desloc_h[usar] * 100 / t.loc[usar, "Deformação Cisalhante (%)"]).abs().median()
print(f"Altura implícita após a correção: {altura_impl:.2f} mm "
      f"(altura corrigida: {linha_resumo['altura corrigida (mm)']:.2f} mm)")
dif_altura = abs(altura_impl / linha_resumo["altura corrigida (mm)"] - 1)
print(f"\nInterpretação: a altura implícita difere da corrigida em {100 * dif_altura:.1f}%, "
      "o que confirma que a escala das deformações foi restaurada.")


# %% ==========================================================================
# ETAPA 1 - PASSO 9 - CONFERÊNCIA FINAL
# -----------------------------------------------------------------------------
# Problema de dados: Garantir que as 11 tabelas estão prontas para a análise.
# Técnica: Verificações automáticas: mesmas 13 colunas, só números, sem
#   ausentes, sem duplicadas e tempo crescente.
# Por que essa técnica: Verificar de forma sistemática (e não por amostragem)
#   evita erros que só apareceriam adiante.
# Resultado: Todas as verificações passam nos 11 ensaios. A tabela mostra
#   também até que ciclo vai cada ensaio, pelo contador do laboratório (de 3 a
#   ~120).
# =============================================================================
colunas_ref = list(ensaios["CP 01 - GC 85"].columns)

conferencia = []
for nome, t in ensaios.items():
    conferencia.append({
        "ensaio": nome,
        "colunas iguais": list(t.columns) == colunas_ref,
        "so numeros": all(pd.api.types.is_numeric_dtype(t[c]) for c in t.columns),
        "ausentes": int(t.isna().sum().sum()),
        "duplicadas": int(t.duplicated().sum()),
        "tempo crescente": bool(t["Tempo (s)"].is_monotonic_increasing),
        "ciclo horizontal max": int(t["Horizontal cycles"].max()),
        "numero de ciclos max": round(float(t["Número de Ciclos"].max()), 1),
    })
conferencia = pd.DataFrame(conferencia)
print("Conferência final das tabelas dos 11 ensaios:\n")
mostrar(conferencia, index=False)
tudo_ok = (conferencia[["colunas iguais", "so numeros", "tempo crescente"]].all().all()
           and (conferencia[["ausentes", "duplicadas"]] == 0).all().all())
print("\nInterpretação: " + ("todas as verificações passam nos 11 ensaios; os dados estão prontos para a análise."
                            if tudo_ok else "há verificações que falham; revisar antes de continuar."))


# %% ==========================================================================
# ETAPA 2 - PASSO 10 - HISTOGRAMA DE UM ENSAIO (EXEMPLO)
# -----------------------------------------------------------------------------
# Problema de dados: Conhecer a distribuição dos valores e procurar valores
#   isolados.
# Técnica: Histograma (40 faixas) da tensão cisalhante de um ensaio (CP 01 - GC
#   85); figura salva em PASTA_FIGURAS.
# Por que essa técnica: O histograma mostra onde os valores se concentram e se
#   há valores isolados, sem supor uma distribuição.
# Resultado: Valores entre ~-105 e +101 kPa, com barras altas nos extremos (a
#   carga oscila entre positivo e negativo, por isso não há um único pico) e
#   poucos valores até -140 kPa.
# =============================================================================
ensaio = "CP 01 - GC 85"
coluna = "Tensão Cisalhante (kPa)"
valores = ensaios[ensaio][coluna]

fig, ax = plt.subplots(figsize=(8, 4.5))
ax.hist(valores, bins=40)
ax.set_xlabel(coluna)
ax.set_ylabel("Número de medições")
ax.set_title(f"Distribuição da tensão cisalhante - ensaio {ensaio}")
fig.tight_layout()
fig.savefig(PASTA_FIGURAS / "hist_exemplo.png", dpi=150)
plt.show()

print(f"Resumo estatístico da tensão cisalhante ({ensaio}):\n")
print(valores.describe().round(2))
print(f"\nInterpretação: os valores vão de {valores.min():.1f} a {valores.max():.1f} kPa, com média perto de "
      f"zero ({valores.mean():.1f} kPa): a carga oscila entre positivo e negativo.")


# %% ==========================================================================
# ETAPA 2 - PASSO 11 - BOXPLOT DE UM ENSAIO (EXEMPLO)
# -----------------------------------------------------------------------------
# Problema de dados: Identificar de forma objetiva quais valores são candidatos
#   a outlier.
# Técnica: Boxplot com a regra de Tukey: os bigodes (linhas além da caixa) vão
#   até Q1 - 1,5·IQR e Q3 + 1,5·IQR (IQR = Q3 - Q1); pontos além deles são
#   candidatos a outlier. Nada é removido.
# Por que essa técnica: Regra simples e conhecida, que não supõe distribuição
#   normal. Candidato a outlier não é erro garantido: só marca o que merece
#   olhar.
# Resultado: Nenhum candidato em 7263 medições (limites de -285 a +288 kPa).
#   Para uma variável que oscila por construção, a regra é pouco sensível.
# =============================================================================
q1, q3 = valores.quantile([0.25, 0.75])
iqr = q3 - q1
limite_inf = q1 - 1.5 * iqr
limite_sup = q3 + 1.5 * iqr
fora = valores[(valores < limite_inf) | (valores > limite_sup)]

fig, ax = plt.subplots(figsize=(8, 3.5))
ax.boxplot(valores, orientation="horizontal", whis=1.5)
ax.set_xlabel(coluna)
ax.set_yticks([])
ax.set_title(f"Boxplot da tensão cisalhante - ensaio {ensaio}")
fig.tight_layout()
fig.savefig(PASTA_FIGURAS / "boxplot_exemplo.png", dpi=150)
plt.show()

print(f"Q1 = {q1:.1f} | Q3 = {q3:.1f} | amplitude interquartil = {iqr:.1f}")
print(f"Limites dos bigodes: {limite_inf:.1f} a {limite_sup:.1f}")
print(f"Pontos fora dos limites: {len(fora)} de {len(valores)}")
if len(fora) == 0:
    print("\nInterpretação: nenhum candidato a outlier; os limites ficam bem além dos dados. "
          "Para uma variável que oscila por construção, a regra é pouco sensível.")
else:
    print(f"\nInterpretação: {len(fora)} candidatos a outlier ({100 * len(fora) / len(valores):.1f}% das medições).")


# %% ==========================================================================
# ETAPA 2 - PASSO 12 - POROPRESSÃO E DEFORMAÇÃO
# -----------------------------------------------------------------------------
# Problema de dados: As duas variáveis ligadas à ruptura (poropressão induzida
#   e deformação cisalhante) precisam ser examinadas.
# Técnica: Função analisar_variavel(): histograma e boxplot lado a lado,
#   limites de Tukey, número de pontos fora e faixa de ciclos em que aparecem.
# Por que essa técnica: A faixa de ciclos dos pontos fora mostra se são ruído
#   espalhado ou um trecho específico do ensaio.
# Resultado: Poropressão: candidatos no início (~0) e no fim (~900 kPa),
#   coerentes com uma variável que cresce no ensaio. Deformação: candidatos só
#   nos últimos ciclos (trecho de ruptura).
# =============================================================================
def analisar_variavel(tabela, coluna, ensaio):
    """Histograma + boxplot de uma coluna; devolve as linhas fora dos bigodes."""
    v = tabela[coluna]
    q1, q3 = v.quantile([0.25, 0.75])
    iqr = q3 - q1
    inf, sup = q1 - 1.5 * iqr, q3 + 1.5 * iqr
    fora = tabela[(v < inf) | (v > sup)]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4))
    ax1.hist(v, bins=40)
    ax1.set_xlabel(coluna)
    ax1.set_ylabel("Número de medições")
    ax1.set_title("Histograma")
    ax2.boxplot(v, orientation="horizontal", whis=1.5)
    ax2.set_xlabel(coluna)
    ax2.set_yticks([])
    ax2.set_title("Boxplot")
    fig.suptitle(f"{coluna} - {ensaio}")
    fig.tight_layout()
    return fig, (q1, q3, inf, sup), fora


ensaio = "CP 01 - GC 85"
tabela = ensaios[ensaio]
ciclos_fora = {}
for coluna, arquivo_fig in [("Poropressão Induzida (kPa)", "poropressao"),
                            ("Deformação Cisalhante (%)", "deformacao_cisalhante")]:
    fig, (q1, q3, inf, sup), fora = analisar_variavel(tabela, coluna, ensaio)
    fig.savefig(PASTA_FIGURAS / f"hist_box_{arquivo_fig}.png", dpi=150)
    plt.show()

    print(f"\n{coluna}")
    print(f"  Q1 = {q1:.2f} | Q3 = {q3:.2f} | limites dos bigodes: {inf:.2f} a {sup:.2f}")
    print(f"  Minimo = {tabela[coluna].min():.2f} | maximo = {tabela[coluna].max():.2f}")
    print(f"  Pontos fora dos limites: {len(fora)} de {len(tabela)}")
    if len(fora) > 0:
        print(f"  Aparecem entre os ciclos {fora['Número de Ciclos'].min():.1f} "
              f"e {fora['Número de Ciclos'].max():.1f} (contador do laboratório)")
        ciclos_fora[coluna] = (len(fora), fora["Número de Ciclos"].min(), fora["Número de Ciclos"].max())

n_g, a_g, b_g = ciclos_fora["Deformação Cisalhante (%)"]
ultimo_ciclo = tabela["Número de Ciclos"].max()
n_p, a_p, b_p = ciclos_fora["Poropressão Induzida (kPa)"]
nas_pontas = a_p <= 0.1 * ultimo_ciclo and b_p >= 0.9 * ultimo_ciclo
print(f"\nInterpretação: na deformação cisalhante, {n_g} candidatos entre os ciclos {a_g:.1f} e {b_g:.1f} "
      + ("(só no trecho final do ensaio, que termina no ciclo " if a_g >= 0.9 * ultimo_ciclo
         else "(espalhados ao longo do ensaio, que termina no ciclo ")
      + f"{ultimo_ciclo:.1f}, pelo contador do laboratório). Na poropressão, {n_p} candidatos entre os ciclos {a_p:.1f} e {b_p:.1f}"
      + (" (nas pontas: início e fim do ensaio)." if nas_pontas else "."))


# %% ==========================================================================
# ETAPA 2 - PASSO 13 - OUTLIERS NOS 11 ENSAIOS
# -----------------------------------------------------------------------------
# Problema de dados: Verificar se o padrão do ensaio-exemplo se repete e se
#   algum ensaio é atípico.
# Técnica: Regra de Tukey aplicada a poropressão, deformação e tensão
#   cisalhante de cada ensaio; tabela (pontos, %, máximo, faixa de ciclos) e
#   boxplots lado a lado.
# Por que essa técnica: Comparar os ensaios na mesma escala destaca os
#   atípicos.
# Resultado: Deformação: candidatos concentrados nos últimos ciclos; tensão
#   cisalhante: nenhum. Um valor de poropressão (CP 05 - GC 95% - REV) excede a
#   tensão vertical inicial. Nada é removido: N e CSR usam só dados até a
#   ruptura, e o Passo 16 mostra que esses pontos vêm depois dela.
# =============================================================================
def pontos_fora(v):
    """Devolve os índices dos pontos fora dos bigodes (regra de Tukey)."""
    q1, q3 = v.quantile([0.25, 0.75])
    iqr = q3 - q1
    return v[(v < q1 - 1.5 * iqr) | (v > q3 + 1.5 * iqr)].index


variaveis = {"Poropressão Induzida (kPa)": "poro",
             "Deformação Cisalhante (%)": "gama",
             "Tensão Cisalhante (kPa)": "tau"}

linhas = []
for nome, t in ensaios.items():
    linha = {"ensaio": nome, "linhas": len(t)}
    for coluna, curto in variaveis.items():
        idx = pontos_fora(t[coluna])
        linha[f"{curto}: fora"] = len(idx)
        linha[f"{curto}: % do ensaio"] = round(100 * len(idx) / len(t), 1)
        linha[f"{curto}: max abs"] = round(t[coluna].abs().max(), 1)
        if len(idx) > 0:
            ciclos = t.loc[idx, "Número de Ciclos"]
            linha[f"{curto}: ciclos"] = f"{ciclos.min():.1f} a {ciclos.max():.1f}"
        else:
            linha[f"{curto}: ciclos"] = "-"
    linhas.append(linha)
tabela_outliers = pd.DataFrame(linhas)
print("Candidatos a outlier (regra de Tukey) por ensaio e variável; 'max abs' = maior valor em módulo:\n")
mostrar(tabela_outliers, index=False)
total_gama, no_final = 0, 0
for nome, t in ensaios.items():
    ciclos_g = t.loc[pontos_fora(t["Deformação Cisalhante (%)"]), "Número de Ciclos"]
    total_gama += len(ciclos_g)
    no_final += int((ciclos_g >= 0.8 * t["Número de Ciclos"].max()).sum())
n_gama = int((tabela_outliers["gama: fora"] > 0).sum())
n_tau = int((tabela_outliers["tau: fora"] > 0).sum())
print(f"\nInterpretação: a deformação cisalhante tem candidatos em {n_gama} dos {len(tabela_outliers)} ensaios, "
      f"{100 * no_final / total_gama:.0f}% deles nos 20% finais do ensaio; a tensão cisalhante, em {n_tau}.")

fig, eixos = plt.subplots(1, 3, figsize=(20, 6))
for ax, (coluna, curto) in zip(eixos, variaveis.items()):
    ax.boxplot([t[coluna] for t in ensaios.values()], orientation="horizontal", whis=1.5)
    ax.set_yticklabels(list(ensaios.keys()))
    ax.set_xlabel(coluna)
    ax.invert_yaxis()
eixos[1].set_xscale("symlog", linthresh=10)  # escala comprimida: os valores vão a centenas de %
eixos[1].set_xlabel("Deformação Cisalhante (%) - escala symlog (linear até ±10, logarítmica além)")
fig.suptitle("Boxplots dos 11 ensaios")
fig.tight_layout()
fig.savefig(PASTA_FIGURAS / "boxplots_11_ensaios.png", dpi=150)
plt.show()


# %% ==========================================================================
# ETAPA 2 - PASSO 14 - DEFORMAÇÃO AO LONGO DO ENSAIO
# -----------------------------------------------------------------------------
# Problema de dados: O boxplot mistura o ensaio inteiro e não mostra em que
#   momento a deformação dispara.
# Técnica: Série de γ em função do número de ciclos (contador do laboratório),
#   um painel por ensaio, cada um com o seu eixo y; tabela do maior |γ| até 80%
#   do ensaio e depois.
# Por que essa técnica: A forma da curva mostra o momento da ruptura e onde
#   começam os valores extremos.
# Resultado: Até 80% do ensaio, o maior |γ| é de 2,4% a 3,0% nos CP 01, 2,3% a
#   5,3% nos CP 05 e 7,6% a 10,7% nos CP 02; depois dispara (34% a 97%). Os CP
#   06 (3 a 4 ciclos) deformam muito desde o início.
# =============================================================================
fig, eixos = plt.subplots(4, 3, figsize=(16, 14))
eixos = eixos.ravel()
for ax, (nome, t) in zip(eixos, ensaios.items()):
    ax.plot(t["Número de Ciclos"], t["Deformação Cisalhante (%)"], linewidth=0.6)
    ax.axhline(0, color="gray", linewidth=0.5)
    ax.set_title(nome)
    ax.set_xlabel("Número de ciclos (contador do laboratório)")
    ax.set_ylabel("Deformação cisalhante (%)")
for ax in eixos[len(ensaios):]:
    ax.set_visible(False)  # sobra 1 quadro (4 x 3 = 12 e há 11 ensaios)
fig.suptitle("Deformação cisalhante ao longo do ensaio (cada painel tem o seu próprio eixo y)")
fig.tight_layout()
fig.savefig(PASTA_FIGURAS / "deformacao_ao_longo_do_ensaio.png", dpi=120)
plt.show()

# Tamanho de |gama| até 80% do ensaio e depois (contador do laboratório)
linhas = []
for nome, t in ensaios.items():
    ciclos_t = t["Número de Ciclos"]
    gama_t = t["Deformação Cisalhante (%)"].abs()
    corte = 0.8 * ciclos_t.max()
    linhas.append({"ensaio": nome, "|gama| máx. até 80% do ensaio (%)": gama_t[ciclos_t <= corte].max(),
                   "|gama| máx. depois de 80% (%)": gama_t[ciclos_t > corte].max()})
gama_80 = pd.DataFrame(linhas)
print("\nMaior |gama| até 80% do ensaio e depois (contador do laboratório):\n")
mostrar(gama_80.round(1), index=False)
antes_80 = gama_80["|gama| máx. até 80% do ensaio (%)"]
depois_80 = gama_80["|gama| máx. depois de 80% (%)"]
precoces = gama_80.loc[antes_80 > 15, "ensaio"].tolist()
print(f"\nInterpretação: até 80% do ensaio o maior |gama| vai de {antes_80.min():.1f}% a {antes_80.max():.1f}%; "
      f"depois chega a {depois_80.min():.0f}% a {depois_80.max():.0f}%: a deformação dispara no trecho final. "
      f"Deformam muito antes de 80% do ensaio (|gama| > 15%): {precoces}.")


# %% ==========================================================================
# ETAPA 3 - PASSO 15 - CONTAGEM DE CICLOS PELO TEMPO
# -----------------------------------------------------------------------------
# Problema de dados: A coluna "Número de Ciclos" do laboratório é um contador
#   por linha do arquivo (+1/128 por linha no começo, +1/60 depois), e não uma
#   medida de tempo; as linhas quase repetidas (Passo 6) também a fazem
#   avançar. N, a variável-resposta, depende dela.
# Técnica: N reconstruído do relógio: com carregamento periódico (T = 10 s), N
#   = (t - t1) / T + 0,25, em que t1 é o instante do 1º pico de tensão (a 1/4
#   de ciclo). Picos por zigue-zague com limiar mínimo de inversão. Cria também
#   γ = deslocamento / altura e ru = 1 - σ'v / σ'v0.
# Por que essa técnica: O tempo é medição direta e uniforme; o contador depende
#   do ritmo de gravação, então manter as linhas quase repetidas não afeta N.
#   Limiares escolhidos por inspeção: o N de gDA é o mesmo com 0,5%, 1% e 2%
#   (Passo 16).
# Resultado: O período medido é de 10 s em todos os ensaios (confirma T) e o
#   contador do laboratório subestima N em cerca de 0,2 a 0,5 ciclo ao fim do
#   ensaio.
# =============================================================================
T_CICLO = 10.0      # s (ensaios a 0,1 Hz)
DELTA_GAMA = 1.0    # %    inversão mínima para contar um pico/vale de γ
DELTA_TAU = 30.0    # kPa  inversão mínima para contar um pico/vale de tensão
N_MIN_PICOS = 0.75  # picos de tensão antes disso (rampa inicial) não entram no CSR


def achar_picos(y, delta):
    """Picos (+1) e vales (-1) alternados de y: lista de (índice, sinal)."""
    picos = []
    i_max = i_min = 0
    sentido = 0                       # 0 = ainda indefinido, +1 subindo, -1 descendo
    for i in range(1, len(y)):
        if y[i] > y[i_max]:
            i_max = i
        if y[i] < y[i_min]:
            i_min = i
        if sentido == 0:
            if y[i] - y[i_min] >= delta:
                sentido, i_max = 1, i
            elif y[i_max] - y[i] >= delta:
                sentido, i_min = -1, i
        elif sentido == 1:
            if y[i_max] - y[i] >= delta:
                picos.append((i_max, 1))
                sentido, i_min = -1, i
        else:
            if y[i] - y[i_min] >= delta:
                picos.append((i_min, -1))
                sentido, i_max = 1, i
    return picos


altura_mm = resumo.set_index("ensaio")["altura corrigida (mm)"]

sinais = {}
for nome, t in ensaios.items():
    tempo = t["Tempo desde o Início do ensaio"].to_numpy(float)
    tau = t["Tensão Cisalhante (kPa)"].to_numpy(float)
    desloc = t["Horizontal Displacement (mm)"].to_numpy(float)
    gama = (desloc - desloc[0]) / altura_mm[nome] * 100
    sv = t["Tensão Vertical Efetiva (kPa)"].to_numpy(float)
    picos_tau = achar_picos(tau, DELTA_TAU)
    sinais[nome] = {"tempo": tempo, "tau": tau, "gama": gama, "ru": 1 - sv / sv[0],
                    "sv0": sv[0], "picos_tau": picos_tau,
                    "picos_gama": achar_picos(gama, DELTA_GAMA),
                    "t1": tempo[picos_tau[0][0]]}   # tempo do 1º pico de tensão


def numero_de_ciclos(s, i):
    """N pelo tempo na linha i do ensaio s."""
    return (s["tempo"][i] - s["t1"]) / T_CICLO + 0.25


linhas = []
for nome, s in sinais.items():
    t_picos = [s["tempo"][i] for i, sinal in s["picos_tau"] if sinal == 1]
    linhas.append({"ensaio": nome,
                   "1º pico de tensão (s)": round(s["t1"], 1),
                   "período medido (s)": round(np.median(np.diff(t_picos)), 2),
                   "N final, contador do laboratório": round(ensaios[nome]["Número de Ciclos"].iloc[-1], 2),
                   "N final, pelo tempo": round(numero_de_ciclos(s, len(s["tempo"]) - 1), 2)})
contagem_n = pd.DataFrame(linhas)
print("Contagem de ciclos por ensaio: contador do laboratório x contagem pelo tempo\n")
mostrar(contagem_n, index=False)
dif_n = contagem_n["N final, pelo tempo"] - contagem_n["N final, contador do laboratório"]
periodos = contagem_n["período medido (s)"]
texto_periodo = (f"é de {periodos.min():.1f} s em todos os ensaios" if periodos.min() == periodos.max()
                 else f"vai de {periodos.min():.1f} a {periodos.max():.1f} s")
sentido = "subestima o" if dif_n.min() > 0 else "difere do"
print(f"\nInterpretação: o período medido entre picos {texto_periodo} (confirma T = {T_CICLO:.0f} s). "
      f"Ao fim do ensaio, o contador do laboratório {sentido} número de ciclos em "
      f"{dif_n.min():.2f} a {dif_n.max():.2f} ciclo.")


# %% ==========================================================================
# ETAPA 3 - PASSO 16 - CICLO DE RUPTURA POR DOIS CRITÉRIOS
# -----------------------------------------------------------------------------
# Problema de dados: Não há uma definição única de "ruptura", e a escolha pode
#   mudar N.
# Técnica: ru >= 0,95 (principal): primeiro instante com ru >= 0,95. γDA >=
#   7,5% (sensibilidade): primeiro meio-ciclo (pico a vale) em que γ varia
#   7,5%. N pelo tempo; sem ruptura, NaN.
# Por que essa técnica: Adota-se ru >= 0,95: ru = 1,0 só ocorre em 1 dos 11
#   ensaios. γDA >= 7,5% é a sensibilidade: indica a ruptura antes do ru e dá
#   um limite inferior ao CSR(15). 7,5% = 1,5 × 5% de deformação axial em dupla
#   amplitude, acima da amplitude de base (±1,5% a ±3,4%).
# Resultado: Nos CP 01 os critérios concordam (razão 0,95 a 0,96); nos CP 02
#   divergem (γDA dá cerca da metade do N de ru). N é robusto aos limiares de
#   picos e às linhas quase repetidas, mas com ru >= 0,90 cai de 2% a 12% (35%
#   no CP 06 - GC 95%).
# =============================================================================
LIM_RU = 0.95
# Dedução do limiar: quando a deformação ocorre sem variação de volume, a deformação cisalhante
# é 1,5 vez a deformação axial; assim, 5% de deformação axial em dupla amplitude corresponde
# a 7,5% de γDA.
LIM_GDA = 7.5   # %


def n_ruptura_ru(s, limite):
    achou = np.where(s["ru"] >= limite)[0]
    return numero_de_ciclos(s, achou[0]) if len(achou) else np.nan


def n_ruptura_gda(s, limite):
    picos, g = s["picos_gama"], s["gama"]
    for k in range(len(picos) - 1):
        curso = abs(g[picos[k + 1][0]] - g[picos[k][0]])
        if curso >= limite:
            return numero_de_ciclos(s, picos[k][0])
    return np.nan


ruptura = pd.DataFrame({
    "ensaio": list(sinais),
    "ru maximo": [round(s["ru"].max(), 3) for s in sinais.values()],
    "N (ru >= 0,95) - principal": [n_ruptura_ru(s, LIM_RU) for s in sinais.values()],
    "N (gDA >= 7,5%) - sensibilidade": [n_ruptura_gda(s, LIM_GDA) for s in sinais.values()],
})
ruptura["razao gDA / ru"] = (ruptura["N (gDA >= 7,5%) - sensibilidade"]
                             / ruptura["N (ru >= 0,95) - principal"])
print("Ciclo de ruptura N por critério (NaN = o critério nunca é atingido):\n")
mostrar(ruptura.round(2), index=False)
razao = ruptura["razao gDA / ru"].dropna()
sem_ru = ruptura.loc[ruptura["N (ru >= 0,95) - principal"].isna(), "ensaio"].tolist()
print(f"\nInterpretação: a razão N(gDA) / N(ru) vai de {razao.min():.2f} a {razao.max():.2f} "
      f"(menor que 1: o critério gDA indica a ruptura antes do ru). "
      f"Ensaios que nunca atingem ru >= 0,95: {sem_ru}.")

# Pontos com ru > 1 (fisicamente impossíveis, Passo 13): ficam depois da ruptura?
depois_da_ruptura = True
for nome, s in sinais.items():
    acima = np.where(s["ru"] > 1)[0]
    if len(acima):
        n_ini, n_fim, n_rup = numero_de_ciclos(s, acima[0]), numero_de_ciclos(s, acima[-1]), n_ruptura_ru(s, LIM_RU)
        depois_da_ruptura &= bool(n_ini > n_rup)
        print(f"\nru > 1 em {nome}: {len(acima)} pontos, entre N = {n_ini:.2f} e {n_fim:.2f}; "
              f"a ruptura (ru >= {LIM_RU:g}) ocorre em N = {n_rup:.2f}.")
print("Interpretação: " + ("os pontos com ru > 1 vêm depois da ruptura; não entram no cálculo de N nem de CSR."
                            if depois_da_ruptura else "ATENÇÃO: há pontos com ru > 1 antes da ruptura."))

# Amplitude de base de γ: média de (curso do meio-ciclo) / 2 nos meio-ciclos que começam entre os
# ciclos 2 e 5, antes da ruptura por γDA. Mostra o nível de deformação que o ensaio já tem no
# carregamento "normal"; o limiar de γDA precisa ficar acima dele.
def amplitude_de_base(s):
    n_gda = n_ruptura_gda(s, LIM_GDA)
    picos, g = s["picos_gama"], s["gama"]
    cursos = [abs(g[picos[k + 1][0]] - g[picos[k][0]]) for k in range(len(picos) - 1)
              if 2 <= numero_de_ciclos(s, picos[k][0]) <= 5 and numero_de_ciclos(s, picos[k][0]) < n_gda]
    return (np.mean(cursos) / 2, len(cursos)) if cursos else (np.nan, 0)


bases = pd.DataFrame({nome: dict(zip(["amplitude de base de γ (±%)", "meio-ciclos usados"],
                                     amplitude_de_base(s))) for nome, s in sinais.items()}).T
bases["meio-ciclos usados"] = bases["meio-ciclos usados"].astype(int)
print("\nAmplitude de base de gama nos ciclos 2 a 5, antes da ruptura por gDA:\n")
mostrar(bases.rename(columns={"amplitude de base de γ (±%)": "amplitude de base de gama (±%)"}).round(2))
amp = bases["amplitude de base de γ (±%)"].dropna()
sem_amp = bases.index[bases["amplitude de base de γ (±%)"].isna()].tolist()
print(f"\nInterpretação: a amplitude de base de gama vai de ±{amp.min():.1f}% a ±{amp.max():.1f}%. O limiar de gDA "
      f"({LIM_GDA:g}%) equivale a ±{LIM_GDA / 2:.2f}%, acima dessa faixa; a margem é menor no {amp.idxmax()} "
      f"(±{amp.max():.1f}%). Sem ciclos 2 a 5 antes da ruptura por gDA: {sem_amp}.")

# Conferências de robustez do N de ruptura (não alteram nenhum resultado):
# limiares de detecção de picos e linhas quase repetidas (Passo 6).
def n_gda_com_limiar(s, delta):
    return n_ruptura_gda({**s, "picos_gama": achar_picos(s["gama"], delta)}, LIM_GDA)


def n_ru_com_limiar_tau(s, delta):
    t1 = s["tempo"][achar_picos(s["tau"], delta)[0][0]]
    achou = np.where(s["ru"] >= LIM_RU)[0]
    return (s["tempo"][achou[0]] - t1) / T_CICLO + 0.25 if len(achou) else np.nan


def n_ru_sem_linhas_quase_repetidas(s, intervalo_minimo=0.05):
    manter = np.concatenate([[True], np.diff(s["tempo"]) >= intervalo_minimo])
    tempo, tau, ru = s["tempo"][manter], s["tau"][manter], s["ru"][manter]
    t1 = tempo[achar_picos(tau, DELTA_TAU)[0][0]]
    achou = np.where(ru >= LIM_RU)[0]
    return (tempo[achou[0]] - t1) / T_CICLO + 0.25 if len(achou) else np.nan


n_gda_ref = np.array([n_ruptura_gda(s, LIM_GDA) for s in sinais.values()])
n_ru_ref = np.array([n_ruptura_ru(s, LIM_RU) for s in sinais.values()])
dif_gama = max(np.nanmax(np.abs(np.array([n_gda_com_limiar(s, d) for s in sinais.values()]) - n_gda_ref))
               for d in (0.5, 2.0))
dif_tau = max(np.nanmax(np.abs(np.array([n_ru_com_limiar_tau(s, d) for s in sinais.values()]) - n_ru_ref))
              for d in (20.0, 40.0))
dif_repetidas = np.nanmax(np.abs(np.array([n_ru_sem_linhas_quase_repetidas(s) for s in sinais.values()]) - n_ru_ref))
print("\nRobustez do N de ruptura (diferença máxima, em ciclos, entre os ensaios):")
print(f"  limiar de picos de deformação (0,5% e 2%, contra {DELTA_GAMA:g}%), critério gDA: {dif_gama:.2f}")
print(f"  limiar de picos de tensão (20 e 40 kPa, contra {DELTA_TAU:g} kPa), critério ru: {dif_tau:.2f}")
print(f"  sem as linhas quase repetidas (Passo 6), critério ru: {dif_repetidas:.2f}")
maior_dif = max(dif_gama, dif_tau, dif_repetidas)
print("Interpretação: " + ("o N de ruptura praticamente não depende dos limiares de detecção de picos nem das "
                           "linhas quase repetidas." if maior_dif < 0.1
                           else "ATENÇÃO: o N de ruptura depende dos limiares ou das linhas quase repetidas."))

# Sensibilidade ao próprio limite de ru (esta é uma escolha, não só um detalhe de cálculo)
n_ru_090 = np.array([n_ruptura_ru(s, 0.90) for s in sinais.values()])
variacao_090 = 100 * (n_ru_090 / n_ru_ref - 1)      # NaN onde ru >= 0,95 nunca é atingido
nomes_ru = list(sinais)
i_min, i_max = int(np.nanargmin(variacao_090)), int(np.nanargmax(variacao_090))
print(f"\nSensibilidade ao limite de ru: com 0.90 em vez de {LIM_RU:.2f}, o N varia de "
      f"{variacao_090[i_min]:.0f}% ({nomes_ru[i_min]}) a {variacao_090[i_max]:.0f}% ({nomes_ru[i_max]}).")
print("Interpretação: o limite de ru não é neutro (o N muda mais nos ensaios curtos); por isso ele é uma "
      "decisão registrada, justificada acima, e o critério gDA acompanha como sensibilidade.")

fig, ax = plt.subplots(figsize=(6, 6))
ax.scatter(ruptura["N (ru >= 0,95) - principal"],
           ruptura["N (gDA >= 7,5%) - sensibilidade"])
deslocamentos = [(4, 4), (4, -9), (-72, 4), (-72, -9)]   # evita sobrepor os nomes
for k, (_, linha) in enumerate(ruptura.dropna(subset=["N (ru >= 0,95) - principal"]).iterrows()):
    ax.annotate(linha["ensaio"], (linha["N (ru >= 0,95) - principal"], linha["N (gDA >= 7,5%) - sensibilidade"]),
                textcoords="offset points", xytext=deslocamentos[k % 4], fontsize=6,
                arrowprops={"arrowstyle": "-", "linewidth": 0.4, "color": "gray"})
ax.text(0.02, 0.02, "CP 06 - GC 85% não atinge ru >= 0,95 (fora do gráfico)", transform=ax.transAxes, fontsize=7)
ax.plot([0.1, 200], [0.1, 200], color="gray", linewidth=0.8, label="N iguais")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("N pelo critério ru >= 0,95 (principal)")
ax.set_ylabel("N pelo critério gDA >= 7,5% (sensibilidade)")
ax.set_title("Ciclo de ruptura: comparação dos critérios")
ax.legend()
fig.tight_layout()
fig.savefig(PASTA_FIGURAS / "ruptura_criterios.png", dpi=150)
plt.show()


# %% ==========================================================================
# ETAPA 3 - PASSO 17 - CSR MEDIDO E EFEITO DO CRITÉRIO
# -----------------------------------------------------------------------------
# Problema de dados: Falta a variável de intensidade do carregamento (CSR) por
#   ensaio e o efeito do critério no resultado.
# Técnica: CSR = média de |tensão cisalhante| nos picos com N >= 0,75 (exclui o
#   1º pico, na rampa inicial de carga) até a ruptura (sem o pós-ruptura),
#   dividida por σ'v0; ajuste CSR = a·N^(-b) em ln-ln, sem os CP 06.
# Por que essa técnica: Os CP 06 ficam fora: rompem em 3 a 4 ciclos, sem picos
#   de tensão válidos para medir o CSR (γDA) e longe do N = 15 de interesse. A
#   lei de potência é a forma usual (reta em log-log) e tem 2 parâmetros para 9
#   pontos.
# Resultado: Lei de potência, critério ru: a = 0,237, b = 0,174, R² = 0,976 e
#   CSR(15) = 0,148 (γDA: 0,139). N = 15 está dentro da faixa de N medida. N e
#   CSR de cada ensaio alimentam os Passos 20 a 22.
# =============================================================================
ENSAIOS_FORA_DO_AJUSTE = ["CP 06 - GC 85%", "CP 06 - GC 95%"]


def csr_medido(s, n_ruptura):
    picos = [abs(s["tau"][i]) for i, _ in s["picos_tau"]
             if N_MIN_PICOS <= numero_de_ciclos(s, i) <= n_ruptura]
    return np.mean(picos) / s["sv0"] if picos else np.nan


def ajustar_potencia(N, csr):
    """CSR = a * N^(-b) por regressão linear em ln-ln."""
    x, y = np.log(np.asarray(N, float)), np.log(np.asarray(csr, float))
    inclinacao, intercepto = np.polyfit(x, y, 1)
    previsto = intercepto + inclinacao * x
    r2 = 1 - np.sum((y - previsto) ** 2) / np.sum((y - y.mean()) ** 2)
    a, b = np.exp(intercepto), -inclinacao
    return {"a": a, "b": b, "R2": r2, "n": len(x), "N minimo": np.exp(x.min()),
            "CSR(15) lei de potencia": a * 15 ** (-b)}


criterios = {"ru >= 0,95 (principal)": "N (ru >= 0,95) - principal",
             "gDA >= 7,5% (sensibilidade)": "N (gDA >= 7,5%) - sensibilidade"}

pontos = {}   # critério -> tabela com N e CSR por ensaio
for rotulo, coluna_n in criterios.items():
    tabela_c = ruptura[["ensaio", coluna_n]].rename(columns={coluna_n: "N"})
    tabela_c["CSR"] = [csr_medido(sinais[e], n) if np.isfinite(n) else np.nan
                       for e, n in zip(tabela_c["ensaio"], tabela_c["N"])]
    tabela_c["no ajuste"] = ~tabela_c["ensaio"].isin(ENSAIOS_FORA_DO_AJUSTE) & tabela_c["CSR"].notna()
    pontos[rotulo] = tabela_c
    print(f"\nCSR medido - {rotulo}")
    mostrar(tabela_c.round(3), index=False)

resultados = {}
for rotulo, tabela_c in pontos.items():
    usados = tabela_c[tabela_c["no ajuste"]]
    resultados[rotulo] = ajustar_potencia(usados["N"], usados["CSR"])
resultados = pd.DataFrame(resultados).T
print("\nAjuste CSR = a * N^(-b), sem os CP 06 (CSR(15) lei de potência = valor da curva em N = 15):")
mostrar(resultados.round(3))

criterio_principal, criterio_sensib = resultados.index
col = "CSR(15) lei de potencia"
dif = resultados.loc[criterio_principal, col] - resultados.loc[criterio_sensib, col]
print(f"{rotulo_exibicao(col)}: ru - gDA = {dif:+.3f} ({100 * dif / resultados.loc[criterio_sensib, col]:+.1f}%)")

print(f"\nInterpretação: pela lei de potência, CSR(15) = {resultados.loc[criterio_principal, 'CSR(15) lei de potencia']:.3f} "
      f"no critério ru e {resultados.loc[criterio_sensib, 'CSR(15) lei de potencia']:.3f} no gDA. O menor N usado no ajuste é "
      f"{resultados.loc[criterio_principal, 'N minimo']:.1f}; N = 15 "
      + ("está dentro da faixa medida." if resultados.loc[criterio_principal, "N minimo"] <= 15
         else "está fora da faixa medida (seria extrapolação)."))
b_ru = resultados.loc[criterio_principal, "b"]
niveis_csr = (pontos[criterio_principal].dropna(subset=["CSR"])
              .assign(nivel=lambda x: x["ensaio"].str.split(" - ").str[0]).groupby("nivel")["CSR"].mean())
print(f"O expoente b = {b_ru:.3f} significa que dobrar N reduz o CSR em {100 * (1 - 2 ** -b_ru):.0f}%. "
      "Níveis de CSR (média por CP): " + ", ".join(f"{nv} = {v:.3f}" for nv, v in niveis_csr.items()) + ".")

fig, ax = plt.subplots(figsize=(9, 6))
for (rotulo, tabela_c), cor in zip(pontos.items(), ["tab:red", "tab:blue"]):
    u = tabela_c[tabela_c["no ajuste"]]
    xs = np.logspace(np.log10(u["N"].min()), np.log10(u["N"].max()), 100)   # só a faixa medida
    ax.scatter(u["N"], u["CSR"], color=cor, label=f"{rotulo} - pontos")
    p = resultados.loc[rotulo]
    ax.plot(xs, p["a"] * xs ** (-p["b"]), color=cor, linewidth=1,
            label=f"{rotulo} - ajuste")
    fora = tabela_c[tabela_c["ensaio"].isin(ENSAIOS_FORA_DO_AJUSTE) & tabela_c["CSR"].notna()]
    if len(fora) > 0:
        ax.scatter(fora["N"], fora["CSR"], color=cor, marker="^", facecolors="none", s=80,
                   label=f"{rotulo} - CP 06 (fora do ajuste)")
ax.axvline(15, color="gray", linewidth=0.7, label="N = 15 (referência)")
ax.set_xscale("log")
ax.set_xlabel("N (número de ciclos pelo tempo) - escala log")
ax.set_ylabel("CSR medido (adimensional)")
ax.set_title("CSR x N por critério de ruptura (CP 06 fora do ajuste; curva só na faixa medida)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(PASTA_FIGURAS / "csr_vs_N_criterios.png", dpi=150)
plt.show()


# %% ==========================================================================
# ETAPA 4 - PASSO 18 - ÍNDICE DE VAZIOS APÓS A CONSOLIDAÇÃO (e_c)
# -----------------------------------------------------------------------------
# Problema de dados: A variável "densidade após a compressão inicial" precisa
#   ser calculada a partir de H0, e0 e do recalque; na planilha, H0 está em cm
#   com rótulo "mm".
# Técnica: Leitura de H0, e0 e GC (aba Dados) e do deslocamento vertical (aba
#   DataCons); e_c = e0 - (recalque / H0)·(1 + e0), com H0 em mm. Recalque (a)
#   = última - 1ª leitura; (b) = só a última.
# Por que essa técnica: Adota-se e_c porque é calculado diretamente dos dados
#   de cada ensaio (índice de vazios inicial e recalque medido), sem depender
#   de parâmetros externos ao ensaio. Recalque (a): convenção do laboratório na
#   aba Consol; (b), comparação.
# Resultado: e_c vai de 0,70 a 0,95; (b) - (a) é de no máximo 0,04 em 10
#   ensaios e 0,10 no CP 05 - GC 85%. As faixas de e_c dos dois GC se
#   sobrepõem.
# =============================================================================
COL_K, COL_AI = 10, 34   # colunas K e AI (índices a partir de 0) da aba Dados


def valor_rotulo(dados, rotulo, coluna):
    """Acha a célula cujo texto é o rótulo e devolve o valor da mesma linha."""
    for i in range(dados.shape[0]):
        for j in range(dados.shape[1]):
            v = dados.iat[i, j]
            if isinstance(v, str) and v.strip().rstrip(":").split(" (")[0].strip() == rotulo:
                return dados.iat[i, coluna]
    return np.nan


def ler_consolidacao(caminho):
    with pd.ExcelFile(caminho) as xls:
        dados = xls.parse([n for n in xls.sheet_names if n.strip().endswith("Dados")][0], header=None)
        cons = xls.parse([n for n in xls.sheet_names if n.strip().endswith("DataCons")][0], header=None)
    desloc = pd.to_numeric(cons[1].iloc[1:], errors="coerce").dropna()
    return {"H0 (mm)": valor_rotulo(dados, "Altura", COL_K) * 10,       # cm -> mm
            "e0": valor_rotulo(dados, "Índice de Vazios", COL_K),
            "GC (%)": valor_rotulo(dados, "Grau de Compactação", COL_K),
            "leitura inicial (mm)": desloc.iloc[0], "leitura final (mm)": desloc.iloc[-1],
            "massa seca inicial (g)": valor_rotulo(dados, "Massa Bruta Seca", COL_K),
            "massa seca final (g)": valor_rotulo(dados, "Massa Bruta Seca Final", COL_AI),
            "e final do laboratorio": valor_rotulo(dados, "Índice de Vazios Final", COL_AI)}


linhas = []
for arquivo in arquivos:
    nome = nome_curto(arquivo)
    linhas.append({"ensaio": nome, **ler_consolidacao(arquivo)})
consol = pd.DataFrame(linhas).set_index("ensaio")

consol["recalque (a) (mm)"] = consol["leitura final (mm)"] - consol["leitura inicial (mm)"]
consol["recalque (b) (mm)"] = consol["leitura final (mm)"]
for letra in ("a", "b"):
    consol[f"e_c ({letra})"] = (consol["e0"] - consol[f"recalque ({letra}) (mm)"]
                                / consol["H0 (mm)"] * (1 + consol["e0"]))
consol["e_c (b) - (a)"] = consol["e_c (b)"] - consol["e_c (a)"]

print("Índice de vazios após a consolidação: e_c (a) = principal, e_c (b) = comparação:\n")
mostrar(consol[["GC (%)", "e0", "H0 (mm)", "recalque (a) (mm)", "recalque (b) (mm)",
              "e_c (a)", "e_c (b)", "e_c (b) - (a)"]].round(3))
print(f"\nMaior diferença em e_c entre (b) e (a): {consol['e_c (b) - (a)'].abs().max():.3f} "
      f"({consol['e_c (b) - (a)'].abs().idxmax()})")
ec85 = consol.loc[consol["GC (%)"] < 90, "e_c (a)"]
ec95 = consol.loc[consol["GC (%)"] > 90, "e_c (a)"]
sobrepoe = ec85.min() < ec95.max() and ec95.min() < ec85.max()
print(f"\nInterpretação: e_c (a) vai de {ec85.min():.2f} a {ec85.max():.2f} no GC 85% e de {ec95.min():.2f} "
      f"a {ec95.max():.2f} no GC 95%; as faixas {'se sobrepõem' if sobrepoe else 'não se sobrepõem'}"
      + (", ou seja, o GC nominal e o e_c carregam informações diferentes." if sobrepoe else "."))


# %% ==========================================================================
# ETAPA 4 - PASSO 19 - REGISTRO DE INCONSISTÊNCIAS DO LABORATÓRIO
# -----------------------------------------------------------------------------
# Problema de dados: A altura no início do cisalhamento (que gera γ) deveria
#   ser H0 - recalque, mas o laboratório não usou sempre a mesma convenção;
#   dois "índices de vazios finais" do laboratório também divergem do e_c.
# Técnica: Comparação da altura gravada com H0 - (a) e H0 - (b) (tolerância
#   0,02 mm) e efeito estimado em γ = h(a) / h gravada - 1. Nada é alterado. Os
#   e finais do laboratório são ignorados (massa seca final ~22% menor que a
#   inicial: não comparáveis).
# Por que essa técnica: γ só entra no critério γDA (sensibilidade); o critério
#   principal (ru) usa σ'v e o CSR usa τ e σ'v0, que não dependem da altura.
#   Logo o efeito de até 2,2% em γ não altera o resultado principal, e nada foi
#   corrigido.
# Resultado: 6 ensaios batem com (b), 2 com (a), 1 com ambas e 2 com nenhuma; o
#   efeito estimado em γ é de até 2,2%.
# =============================================================================
registro = pd.DataFrame(index=consol.index)
registro["altura gravada (mm)"] = resumo.set_index("ensaio")["altura corrigida (mm)"]
registro["H0 - (a)"] = consol["H0 (mm)"] - consol["recalque (a) (mm)"]
registro["H0 - (b)"] = consol["H0 (mm)"] - consol["recalque (b) (mm)"]


def convencao_que_bate(linha, tol=0.02):
    ok_a = abs(linha["altura gravada (mm)"] - linha["H0 - (a)"]) < tol
    ok_b = abs(linha["altura gravada (mm)"] - linha["H0 - (b)"]) < tol
    if ok_a and ok_b:
        return "(a) e (b) iguais"
    return "(a)" if ok_a else "(b)" if ok_b else "nenhuma"


registro["bate com"] = registro.apply(convencao_que_bate, axis=1)
registro["efeito em gamma (%)"] = 100 * (registro["H0 - (a)"] / registro["altura gravada (mm)"] - 1)
print("a) Altura no início do cisalhamento x convenção do recalque:")
mostrar(registro.round(3))
print("\n   Contagem:", registro["bate com"].value_counts().to_dict())
print(f"   Maior efeito estimado em gamma: {registro['efeito em gamma (%)'].abs().max():.1f}%")

print("\nb) Índices de vazios finais do laboratório (ignorados):")
lab = consol.dropna(subset=["e final do laboratorio"])
mostrar(pd.DataFrame({"e final do laboratorio": lab["e final do laboratorio"],
                    "e_c (a) pela formula": lab["e_c (a)"],
                    "massa seca inicial (g)": lab["massa seca inicial (g)"],
                    "massa seca final (g)": lab["massa seca final (g)"]}).round(3))
queda_massa = 100 * (1 - lab["massa seca final (g)"].sum() / lab["massa seca inicial (g)"].sum())
print(f"\nInterpretação: a altura gravada pelo laboratório não segue uma única convenção "
      f"({registro['bate com'].value_counts().to_dict()}); o efeito estimado em gamma é de até "
      f"{registro['efeito em gamma (%)'].abs().max():.1f}%. Os índices de vazios finais do laboratório usam "
      f"massa seca final cerca de {queda_massa:.0f}% menor que a inicial e foram ignorados.")


# %% ==========================================================================
# ETAPA 4 - PASSO 20 - TRANSFORMAÇÃO LOGARÍTMICA E CORRELAÇÕES SIMPLES
# -----------------------------------------------------------------------------
# Problema de dados: N varia de ~11 a ~120 ciclos, o que distorce medidas
#   lineares; com 9 observações, os testes usuais pressupõem normalidade.
# Técnica: Logaritmo (ln N, ln CSR); correlações de Pearson, Spearman e Kendall
#   de N e ln N com CSR, GC e e_c; p-valor exato por permutação (9! = 362.880
#   ordenações).
# Por que essa técnica: O log reduz o peso dos ensaios longos; Spearman e
#   Kendall usam só a ordem; o teste de permutação não supõe distribuição.
# Resultado: N depende fortemente do CSR (Pearson de ln N: -0,99; Spearman:
#   -0,88, p = 0,003). GC e e_c não mostram relação com N (|r| até 0,43, p >=
#   0,26).
# =============================================================================
NOME_PONTOS = "ru >= 0,95 (principal)"
base = pontos[NOME_PONTOS]
base = base[base["no ajuste"]].set_index("ensaio")[["N", "CSR"]].copy()
base["GC (%)"] = consol.loc[base.index, "GC (%)"]
base["e_c (a)"] = consol.loc[base.index, "e_c (a)"]
base["e_c (b)"] = consol.loc[base.index, "e_c (b)"]
base["ln N"] = np.log(base["N"])
base["ln CSR"] = np.log(base["CSR"])
print("Base da análise (9 ensaios): N pelo critério ru >= 0,95, CSR, GC (%), e_c e logaritmos:\n")
mostrar(base.round(3))

PERMUTACOES = {}


def todas_permutacoes(n):
    if n not in PERMUTACOES:
        PERMUTACOES[n] = np.array(list(permutations(range(n))), dtype=np.int8)
    return PERMUTACOES[n]


def _pearson_perm(x, Y):
    """Pearson entre x e cada linha de Y (várias ordenações de y de uma vez)."""
    xs = (x - x.mean()) / x.std()
    Ys = (Y - Y.mean(axis=1, keepdims=True)) / Y.std(axis=1, keepdims=True)
    return Ys @ xs / len(x)


def _kendall_perm(x, Y):
    """Kendall (pares concordantes - discordantes) / número de pares."""
    n = len(x)
    soma = np.zeros(Y.shape[0])
    for i in range(n):
        for j in range(i + 1, n):
            soma += np.sign(x[i] - x[j]) * np.sign(Y[:, i] - Y[:, j])
    return soma / (n * (n - 1) / 2)


def correlacoes(x, y):
    """Pearson, Spearman e Kendall entre x e y, com p-valor exato (permutação)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    rx, ry = pd.Series(x).rank().to_numpy(), pd.Series(y).rank().to_numpy()
    perms = todas_permutacoes(len(x))
    metodos = {"Pearson": (_pearson_perm, x, y),
               "Spearman": (_pearson_perm, rx, ry),
               "Kendall": (_kendall_perm, x, y)}
    saida = {}
    for nome, (funcao, xx, yy) in metodos.items():
        observado = funcao(xx, yy[None, :])[0]
        todas = funcao(xx, yy[perms])
        p = np.mean(np.abs(todas) >= abs(observado) - 1e-12)
        saida[nome] = (observado, p)
    return saida


def tabela_correlacoes(y, nome_y, variaveis):
    linhas = []
    for nome_x, x in variaveis.items():
        r = correlacoes(x, y)
        linha = {"y": nome_y, "x": nome_x}
        for metodo, (valor, p) in r.items():
            linha[metodo] = round(valor, 3)
            linha[f"p {metodo}"] = round(p, 3)
        linhas.append(linha)
    return pd.DataFrame(linhas)


variaveis_x = {"CSR": base["CSR"], "GC (%)": base["GC (%)"],
               "e_c (a)": base["e_c (a)"], "e_c (b) [comparação]": base["e_c (b)"]}
print("\nCorrelações simples (9 ensaios, p-valor exato por permutação):\n")
tab_simples = pd.concat([tabela_correlacoes(base["N"], "N", variaveis_x),
                         tabela_correlacoes(base["ln N"], "ln N", variaveis_x)])
mostrar(tab_simples, index=False)
lnn_csr = tab_simples[(tab_simples["y"] == "ln N") & (tab_simples["x"] == "CSR")].iloc[0]
dens = tab_simples[tab_simples["x"].isin(["GC (%)", "e_c (a)"])]
print(f"\nInterpretação: ln N tem forte correlação com o CSR (Pearson {lnn_csr['Pearson']:.2f}; "
      f"Spearman {lnn_csr['Spearman']:.2f}, p = {lnn_csr['p Spearman']:.3f}). Com GC e e_c, a maior "
      f"correlação em módulo é {dens[['Pearson', 'Spearman', 'Kendall']].abs().max().max():.2f} "
      f"(menor p = {dens[['p Pearson', 'p Spearman', 'p Kendall']].min().min():.2f}): "
      "nenhuma relação detectada com N.")

print("\nCorrelações entre as variáveis explicativas (para ver sobreposição):")
explicativas = {"GC (%)": base["GC (%)"], "e_c (a)": base["e_c (a)"]}
corr_csr = tabela_correlacoes(base["CSR"], "CSR", explicativas)
corr_gc_ec = tabela_correlacoes(base["GC (%)"], "GC (%)", {"e_c (a)": base["e_c (a)"]})
mostrar(corr_csr, index=False)
mostrar(corr_gc_ec, index=False)
r_csr_gc = corr_csr.loc[corr_csr["x"] == "GC (%)", "Pearson"].iloc[0]
r_gc_ec, p_gc_ec = corr_gc_ec["Pearson"].iloc[0], corr_gc_ec["p Pearson"].iloc[0]
n_ec = tab_simples[(tab_simples["y"] == "ln N") & (tab_simples["x"] == "e_c (a)")].iloc[0]
print(f"\nInterpretação: o GC e o e_c se sobrepõem em parte (Pearson {r_gc_ec:.2f}, p = {p_gc_ec:.2f}); o CSR é "
      f"independente do GC (Pearson {r_csr_gc:.2f}), como esperado pelo desenho dos ensaios. O sinal de e_c com "
      f"ln N (Pearson {n_ec['Pearson']:+.2f}) "
      + ("é positivo (amostra mais fofa aguentando mais ciclos), contrário ao esperado, " if n_ec["Pearson"] > 0
         else "é negativo, como esperado, ")
      + f"mas não significativo (p = {n_ec['p Pearson']:.2f}) e confundido pelo CSR.")


# %% ==========================================================================
# ETAPA 4 - PASSO 21 - RESÍDUOS DO AJUSTE ln N x ln CSR
# -----------------------------------------------------------------------------
# Problema de dados: Como N depende muito do CSR, o efeito de GC e e_c pode
#   ficar escondido na correlação direta.
# Técnica: Regressão ln N = c + d·ln CSR (N é a resposta; o CSR é imposto) e
#   correlação do resíduo com GC e e_c (3 métodos, p exato).
# Por que essa técnica: O resíduo é o que o CSR não explica; correlacioná-lo
#   com a densidade isola esse efeito.
# Resultado: R² = 0,976; resíduos de -19% a +32% em N. Resíduo x GC e e_c: |r|
#   até 0,30 (só |r| > 0,67 seria significativo): densidade não detectada com 9
#   ensaios. Por isso GC 85/95 e REV são tratados como réplicas de cada nível
#   de CSR (Passo 22), como hipótese de trabalho.
# =============================================================================
d, c = np.polyfit(base["ln CSR"], base["ln N"], 1)
base["ln N previsto"] = c + d * base["ln CSR"]
base["residuo"] = base["ln N"] - base["ln N previsto"]
base["fator exp(residuo)"] = np.exp(base["residuo"])
r2 = 1 - np.sum(base["residuo"] ** 2) / np.sum((base["ln N"] - base["ln N"].mean()) ** 2)
print(f"Ajuste: ln N = {c:.3f} + {d:.3f} * ln CSR   (R² = {r2:.3f}, n = {len(base)})")
mostrar(base[["GC (%)", "e_c (a)", "CSR", "N", "ln N", "ln N previsto", "residuo",
            "fator exp(residuo)"]].round(3))
print(f"\nInterpretação: o ajuste explica {100 * r2:.1f}% da variação de ln N; o N observado fica entre "
      f"{100 * (np.exp(base['residuo'].min()) - 1):+.0f}% e {100 * (np.exp(base['residuo'].max()) - 1):+.0f}% "
      "do N previsto pela curva.")

variaveis_res = {"GC (%)": base["GC (%)"], "e_c (a)": base["e_c (a)"],
                 "e_c (b) [comparação]": base["e_c (b)"]}
print("\nCorrelação do RESÍDUO com GC e e_c (p-valor exato por permutação):\n")
tab_res = tabela_correlacoes(base["residuo"], "residuo", variaveis_res)
mostrar(tab_res, index=False)

fig, eixos = plt.subplots(1, 3, figsize=(16, 4.8))
eixos[0].scatter(base["ln CSR"], base["ln N"])
xs = np.linspace(base["ln CSR"].min(), base["ln CSR"].max(), 50)
eixos[0].plot(xs, c + d * xs, color="gray")
eixos[0].set_xlabel("ln CSR (ln = logaritmo natural)")
eixos[0].set_ylabel("ln N")
eixos[0].set_title("Ajuste ln N = c + d ln CSR")
for ax, coluna in zip(eixos[1:], ["GC (%)", "e_c (a)"]):
    ax.scatter(base[coluna], base["residuo"])
    ax.axhline(0, color="gray", linewidth=0.8)
    ax.set_xlabel(coluna)
    ax.set_ylabel("resíduo = ln N observado - previsto (positivo: aguentou mais ciclos)")
    ax.set_title(f"Resíduo x {coluna}")
fig.tight_layout()
fig.savefig(PASTA_FIGURAS / "correlacoes_residuos.png", dpi=150)
plt.show()

# |r| mínimo para significância a 5% (bilateral) com n = 9: t de Student com
# n - 2 = 7 graus de liberdade, t crítico = 2,365  ->  r = t / sqrt(t^2 + 7)
T_CRITICO_7GL = 2.365
r_critico = T_CRITICO_7GL / np.sqrt(T_CRITICO_7GL ** 2 + (len(base) - 2))
print(f"\nInterpretação: com n = {len(base)} ensaios, só correlações com |r| > {r_critico:.2f} "
      "seriam significativas a 5%.")
maior_r = tab_res[["Pearson", "Spearman", "Kendall"]].abs().max().max()
if maior_r < r_critico:
    print(f"As correlações do resíduo com GC e com e_c ficaram abaixo desse limite "
          f"(maior |r| = {maior_r:.2f}).")
    print("Conclusão: efeito da densidade NÃO DETECTADO com 9 ensaios; isso NÃO significa "
          "que a densidade não importa (o teste tem pouco poder para efeitos menores).")
    print("Consequência: GC 85/95 e REV são tratados como réplicas do mesmo nível de CSR no Passo 22 "
          "(hipótese de trabalho, não prova).")
else:
    print(f"ATENÇÃO: há correlação do resíduo acima do limite (maior |r| = {maior_r:.2f}); "
          "avaliar com cuidado, pois ainda são só 9 ensaios.")


# %% ==========================================================================
# ETAPA 5 - PASSO 22 - CURVA DE RESISTÊNCIA (PCHIP) E CSR EM N = 15
# -----------------------------------------------------------------------------
# Problema de dados: Obter o CSR em N = 15, valor de referência, quando nenhum
#   ensaio rompeu em exatamente 15 ciclos.
# Técnica: Médias geométricas por nível de CSR (CP 01, CP 05, CP 02), agrupando
#   GC 85/95 e REV (Passo 21), e interpolação cúbica monotônica (PCHIP) de ln
#   CSR em função de ln N. O PCHIP é a estimativa de referência.
# Por que essa técnica: Os 9 ensaios são réplicas de só 3 níveis; interpolar
#   por todos faria a curva oscilar (a saída conta os pares fora de ordem).
#   Médias geométricas (média na escala log) reduzem o ruído; o PCHIP não cria
#   oscilações.
# Resultado: CSR(15) = 0,148 (ru) e 0,141 (gDA), a até 1,4% da lei de potência
#   (0,148 e 0,139), conferência por outro método. Sem os REV, muda menos de
#   1%. A incerteza do valor está no Passo 23.
# =============================================================================
# Nota: a lei de potência (Passo 17) é uma conferência por outro método. Não é totalmente
# independente, porque usa os mesmos dados e os 3 níveis estão quase alinhados em escala
# log-log.
N_REFERENCIA = 15


def nivel_de_csr(ensaio):
    """'CP 01 - GC 85' -> 'CP 01' (cada CP foi ensaiado com um CSR próprio)."""
    return ensaio.split(" - ")[0]


curvas = {}
for rotulo in criterios:
    pts = pontos[rotulo]
    pts = pts[pts["no ajuste"]].copy()
    pts["nivel"] = pts["ensaio"].map(nivel_de_csr)
    pts["ln N"], pts["ln CSR"] = np.log(pts["N"]), np.log(pts["CSR"])

    # quantos pares de pontos violam a ordem esperada (CSR cai quando N cresce)?
    ordenado = pts.sort_values("ln N")
    violacoes = int((np.diff(ordenado["ln CSR"].to_numpy()) > 0).sum())

    medias = pts.groupby("nivel").agg(n=("N", "size"), lnN=("ln N", "mean"),
                                      lnCSR=("ln CSR", "mean")).sort_values("lnN")
    medias["N (media geom.)"] = np.exp(medias["lnN"])
    medias["CSR (media geom.)"] = np.exp(medias["lnCSR"])
    pchip = PchipInterpolator(medias["lnN"].to_numpy(), medias["lnCSR"].to_numpy())
    dentro = medias["lnN"].min() <= np.log(N_REFERENCIA) <= medias["lnN"].max()
    csr15_pchip = float(np.exp(pchip(np.log(N_REFERENCIA))))
    csr15_pot = resultados.loc[rotulo, "CSR(15) lei de potencia"]
    curvas[rotulo] = {"pts": pts, "medias": medias, "pchip": pchip, "dentro": dentro,
                      "csr15_pchip": csr15_pchip, "csr15_pot": csr15_pot}

    print(f"\n{rotulo}")
    mostrar(medias[["n", "N (media geom.)", "CSR (media geom.)"]].round(3))
    print(f"  Pares de pontos fora da ordem esperada (entre os 9): {violacoes}")
    print(f"  N = {N_REFERENCIA} dentro do intervalo das médias "
          f"({medias['N (media geom.)'].min():.1f} a {medias['N (media geom.)'].max():.1f})? "
          f"{'sim' if dentro else 'NÃO - seria extrapolação'}")

comparacao = pd.DataFrame({
    rotulo: {"CSR(15) PCHIP": curva["csr15_pchip"],
             "CSR(15) lei de potencia": curva["csr15_pot"]}
    for rotulo, curva in curvas.items()}).T
comparacao["PCHIP - potencia"] = comparacao["CSR(15) PCHIP"] - comparacao["CSR(15) lei de potencia"]
comparacao["diferenca (%)"] = 100 * comparacao["PCHIP - potencia"] / comparacao["CSR(15) lei de potencia"]
print("\nCSR(15) pelo PCHIP e pela lei de potência:")
mostrar(comparacao.round(4))
print(f"\nInterpretação: o CSR(15) pelo PCHIP é {comparacao.iloc[0]['CSR(15) PCHIP']:.3f} (critério ru) e "
      f"{comparacao.iloc[1]['CSR(15) PCHIP']:.3f} (gDA); a interpolação PCHIP e a lei de potência "
      f"diferem em no máximo {comparacao['diferenca (%)'].abs().max():.1f}%.")
principal_r, sensib_r = comparacao.index
dif_crit = (comparacao.loc[principal_r, "CSR(15) PCHIP"]
            - comparacao.loc[sensib_r, "CSR(15) PCHIP"])
print(f"\nDiferença entre critérios (PCHIP): ru - gDA = {dif_crit:+.4f} "
      f"({100 * dif_crit / comparacao.loc[sensib_r, 'CSR(15) PCHIP']:+.1f}%)")

# Sensibilidade: CSR(15) pelo PCHIP sem os 3 ensaios REV (6 ensaios, mesmos 3 níveis de CSR)
def csr15_pchip_sem_rev(pts):
    pts = pts[~pts["ensaio"].str.contains("REV")]
    m = pts.groupby("nivel")[["ln N", "ln CSR"]].mean().sort_values("ln N")
    return float(np.exp(PchipInterpolator(m["ln N"].to_numpy(), m["ln CSR"].to_numpy())(np.log(N_REFERENCIA))))


sem_rev = {r: csr15_pchip_sem_rev(c["pts"]) for r, c in curvas.items()}
pct_rev = {r: 100 * (sem_rev[r] / curvas[r]["csr15_pchip"] - 1) for r in curvas}
pct_criterios = 100 * dif_crit / comparacao.loc[sensib_r, "CSR(15) PCHIP"]
print("\nSensibilidade: CSR(15) pelo PCHIP sem os 3 ensaios REV (6 ensaios, mesmos 3 níveis de CSR):")
for r, c in curvas.items():
    print(f"  {r}: {sem_rev[r]:.4f} (com REV: {c['csr15_pchip']:.4f}; diferença {pct_rev[r]:+.2f}%)")
print(f"Interpretação: excluir os REV muda o CSR(15) em até {max(abs(v) for v in pct_rev.values()):.1f}%, "
      f"contra {abs(pct_criterios):.1f}% do efeito da escolha do critério: "
      + ("a decisão de incluir os REV é pouco relevante para o resultado."
         if max(abs(v) for v in pct_rev.values()) < abs(pct_criterios) / 3
         else "ATENÇÃO: a inclusão dos REV pesa no resultado; avaliar."))

fig, eixos = plt.subplots(1, 2, figsize=(14, 5.5), sharey=True)
for ax, (rotulo, curva) in zip(eixos, curvas.items()):
    pts, medias = curva["pts"], curva["medias"]
    ax.scatter(pts["N"], pts["CSR"], color="tab:gray", label="9 ensaios (individuais)")
    ax.scatter(medias["N (media geom.)"], medias["CSR (media geom.)"], color="black",
               marker="s", s=70, label="médias dos 3 níveis de CSR")
    lnn = np.linspace(medias["lnN"].min(), medias["lnN"].max(), 200)
    ax.plot(np.exp(lnn), np.exp(curva["pchip"](lnn)), color="tab:red", label="PCHIP: interpolação cúbica monotônica (ln-ln)")
    xs = np.logspace(np.log10(medias["N (media geom.)"].min()),
                     np.log10(medias["N (media geom.)"].max()), 100)
    p = resultados.loc[rotulo]
    ax.plot(xs, p["a"] * xs ** (-p["b"]), "--", color="tab:blue", label="lei de potência")
    ax.axvline(N_REFERENCIA, color="gray", linewidth=0.7)
    ax.scatter([N_REFERENCIA], [curva["csr15_pchip"]], color="tab:red", marker="*", s=150, zorder=5)
    ax.annotate(f"CSR(15) = {curva['csr15_pchip']:.3f}", (N_REFERENCIA, curva["csr15_pchip"]),
                textcoords="offset points", xytext=(8, 8), fontsize=9)
    ax.set_xscale("log")
    ax.set_xlabel("N (número de ciclos pelo tempo) - escala log")
    ax.set_title(rotulo)
    ax.legend(fontsize=8)
eixos[0].set_ylabel("CSR (adimensional)")
fig.suptitle("Curva de resistência: interpolação PCHIP pelas médias dos níveis de CSR x lei de potência")
fig.tight_layout()
fig.savefig(PASTA_FIGURAS / "curva_resistencia_pchip.png", dpi=150)
plt.show()


# %% ==========================================================================
# ETAPA 5 - PASSO 23 - INTERVALO DO CSR(15) POR REAMOSTRAGEM EXATA
# -----------------------------------------------------------------------------
# Problema de dados: Quanto o CSR(15) variaria se os ensaios fossem repetidos?
# Técnica: Reamostragem com reposição dentro de cada nível de CSR, enumerando
#   as 27.648 combinações; em cada uma, médias, PCHIP e CSR(15); percentis
#   2,5%, 50% e 97,5%.
# Por que essa técnica: Com grupos de 2 a 4 ensaios, enumerar evita sorteio e
#   semente. Reamostrar grupos tão pequenos tende a subestimar a variabilidade:
#   o intervalo é um limite inferior.
# Resultado: CSR(15): 0,148 [0,146; 0,150] (ru) e 0,141 [0,138; 0,144] (γDA). A
#   diferença entre critérios (+0,0075) supera o intervalo; o CP 05 domina a
#   variação. Só cobre a variação entre ensaios repetidos.
# =============================================================================
def csr15_a_partir_das_medias(ln_n, ln_csr):
    """PCHIP em ln-ln pelas médias dos níveis e CSR em N = 15."""
    ordem = np.argsort(ln_n)
    x, y = np.asarray(ln_n)[ordem], np.asarray(ln_csr)[ordem]
    if np.any(np.diff(x) <= 0) or not (x[0] <= np.log(N_REFERENCIA) <= x[-1]):
        return np.nan
    return float(np.exp(PchipInterpolator(x, y)(np.log(N_REFERENCIA))))


rotulos = list(curvas)
niveis = sorted(curvas[rotulos[0]]["pts"]["nivel"].unique())
dados_nivel = {r: {nv: curvas[r]["pts"][curvas[r]["pts"]["nivel"] == nv][["ln N", "ln CSR"]].to_numpy()
                   for nv in niveis} for r in rotulos}
# mesmos ensaios, na mesma ordem, nos dois critérios (necessário para usar a mesma combinação)
for nv in niveis:
    assert (curvas[rotulos[0]]["pts"].query("nivel == @nv")["ensaio"].tolist()
            == curvas[rotulos[1]]["pts"].query("nivel == @nv")["ensaio"].tolist())

# todas as combinações: para cada nível com n ensaios, n sorteios com reposição (n^n)
sorteios_por_nivel = [list(product(range(len(dados_nivel[rotulos[0]][nv])),
                                   repeat=len(dados_nivel[rotulos[0]][nv]))) for nv in niveis]
combinacoes = list(product(*sorteios_por_nivel))
total_comb = f"{len(combinacoes):,}".replace(",", ".")
print(f"Níveis: {niveis} | combinações exatas: {total_comb}")

csr15 = {r: np.empty(len(combinacoes)) for r in rotulos}
for k, combo in enumerate(combinacoes):
    for r in rotulos:
        medias = [dados_nivel[r][nv][list(idx)].mean(axis=0) for nv, idx in zip(niveis, combo)]
        ln_n, ln_csr = zip(*medias)
        csr15[r][k] = csr15_a_partir_das_medias(ln_n, ln_csr)

linhas = []
for r in rotulos:
    v = csr15[r]
    p025, p50, p975 = np.nanpercentile(v, [2.5, 50, 97.5])
    linhas.append({"criterio": r, "CSR(15) Passo 22": curvas[r]["csr15_pchip"],
                   "mediana": p50, "2,5%": p025, "97,5%": p975,
                   "largura (% da mediana)": 100 * (p975 - p025) / p50,
                   "combinacoes validas": int(np.isfinite(v).sum()),
                   "valores distintos": len(np.unique(np.round(v, 9)))})
mostrar(pd.DataFrame(linhas).set_index("criterio").round(4))

# contribuição de cada nível: só ele é reamostrado; os outros ficam com todos os ensaios
linhas = []
for r in rotulos:
    for livre in niveis:
        n_livre = len(dados_nivel[r][livre])
        valores = []
        for idx in product(range(n_livre), repeat=n_livre):
            medias = [dados_nivel[r][nv][list(idx)].mean(axis=0) if nv == livre
                      else dados_nivel[r][nv].mean(axis=0) for nv in niveis]
            ln_n, ln_csr = zip(*medias)
            valores.append(csr15_a_partir_das_medias(ln_n, ln_csr))
        linhas.append({"criterio": r, "nivel reamostrado": livre, "ensaios": n_livre,
                       "desvio padrao do CSR(15)": np.std(valores),
                       "valores distintos": len(np.unique(np.round(valores, 9)))})
print("\nContribuição de cada nível para a variação do CSR(15) (só ele é reamostrado):")
mostrar(pd.DataFrame(linhas).round(5), index=False)
print("Desvio padrão com todos os níveis reamostrados: "
      + " | ".join(f"{r}: {np.std(csr15[r]):.5f}" for r in rotulos))

dif = csr15[rotulos[0]] - csr15[rotulos[1]]
d025, d50, d975 = np.nanpercentile(dif, [2.5, 50, 97.5])
print(f"\nDiferença entre critérios (mesma combinação), CSR(15) {rotulos[0]} - {rotulos[1]}:")
print(f"  mediana = {d50:+.4f} | intervalo 2,5% a 97,5% = {d025:+.4f} a {d975:+.4f}")
print(f"  fração das combinações em que ru > gDA: {np.mean(dif > 0):.3f}")
ic = {r: np.nanpercentile(csr15[r], [2.5, 50, 97.5]) for r in rotulos}
print(f"\nInterpretação: CSR(15) = {ic[rotulos[0]][1]:.3f} (intervalo {ic[rotulos[0]][0]:.3f} a "
      f"{ic[rotulos[0]][2]:.3f}) pelo critério ru e {ic[rotulos[1]][1]:.3f} "
      f"({ic[rotulos[1]][0]:.3f} a {ic[rotulos[1]][2]:.3f}) pelo gDA. O intervalo cobre só a variação "
      "entre ensaios repetidos, não erros sistemáticos do equipamento.")

fig, eixos = plt.subplots(1, 2, figsize=(14, 5), sharex=True)
for ax, r in zip(eixos, rotulos):
    v = csr15[r][np.isfinite(csr15[r])]
    p025, p50, p975 = np.percentile(v, [2.5, 50, 97.5])
    ax.hist(v, bins=40, color="tab:gray", edgecolor="white")
    ax.axvline(p50, color="tab:red", label=f"mediana = {p50:.3f}")
    ax.axvline(p025, color="tab:red", linestyle="--", label=f"2,5% = {p025:.3f}")
    ax.axvline(p975, color="tab:red", linestyle="--", label=f"97,5% = {p975:.3f}")
    ax.axvline(curvas[r]["csr15_pchip"], color="black", linestyle=":",
               label=f"valor com os 9 ensaios (Passo 22) = {curvas[r]['csr15_pchip']:.3f}")
    ax.set_title(r)
    ax.set_xlabel("CSR(15)")
    ax.legend(fontsize=8)
eixos[0].set_ylabel("número de combinações (de 27.648)")
fig.suptitle("Distribuição do CSR(15) em todas as reamostragens possíveis (27.648)")
fig.tight_layout()
fig.savefig(PASTA_FIGURAS / "csr15_reamostragem.png", dpi=150)
plt.show()


# %% ===========================================================================
# CONCLUSÕES
# -----------------------------------------------------------------------------
# Resumo dos resultados do trabalho. Todos os valores abaixo são calculados a
# partir das variáveis dos passos anteriores, e não digitados.
# =============================================================================
ic_ru = np.nanpercentile(csr15[rotulos[0]], [2.5, 50, 97.5])
ic_gda = np.nanpercentile(csr15[rotulos[1]], [2.5, 50, 97.5])
dif_csr15 = csr15[rotulos[0]] - csr15[rotulos[1]]
dif_pct = 100 * np.nanmedian(dif_csr15) / ic_gda[1]
lnn_csr_linha = tab_simples[(tab_simples["y"] == "ln N") & (tab_simples["x"] == "CSR")].iloc[0]

print("CONCLUSÕES\n")
print("1) Tratamento e exploração dos dados (Etapas 1 e 2)")
print(f"   {int(ausentes.sum().sum())} valores ausentes preenchidos (poropressão inicial = 0), {int(erro.sum())} altura corrigida "
      "(CP 02 - GC 95%) e nenhuma linha removida.")
print(f"   As linhas quase repetidas ({quase['% das linhas'].min():.0f} a {quase['% das linhas'].max():.0f}% das linhas) "
      f"foram mantidas: removê-las muda o N de ruptura em no máximo {dif_repetidas:.2f} ciclo (Passo 16).")
print(f"   Os candidatos a outlier de deformação ficam no trecho final ({100 * no_final / total_gama:.0f}% nos 20% finais); "
      "como N e CSR usam só dados até a ruptura, não os afetam.")
print("\n2) CSR em 15 ciclos (intensidade de carregamento que leva a amostra à ruptura em 15 ciclos)")
print(f"   Critério ru >= 0,95 (principal): {ic_ru[1]:.3f}, intervalo de 2,5% a 97,5% = {ic_ru[0]:.3f} a {ic_ru[2]:.3f}")
print(f"   Critério gDA >= 7,5% (sensibilidade): {ic_gda[1]:.3f}, intervalo = {ic_gda[0]:.3f} a {ic_gda[2]:.3f}")
print(f"   Pela lei de potência (conferência por outro método, não totalmente independente), os valores são próximos: "
      f"{resultados.loc[criterio_principal, 'CSR(15) lei de potencia']:.3f} (ru) e "
      f"{resultados.loc[criterio_sensib, 'CSR(15) lei de potencia']:.3f} (gDA).")
print(f"   Sem os 3 REV, o CSR(15) muda {pct_rev[rotulos[0]]:+.1f}% (ru) e {pct_rev[rotulos[1]]:+.1f}% (gDA).")
print("\n3) Efeito da escolha do critério de ruptura")
print(f"   No CSR(15), o critério ru fica {np.nanmedian(dif_csr15):+.4f} ({dif_pct:+.1f}%) acima do gDA, em "
      f"{100 * np.mean(dif_csr15 > 0):.0f}% das reamostragens: a escolha do critério pesa mais que a variação entre ensaios repetidos.")
print("\n4) Correlações")
print(f"   N depende fortemente do CSR (ln N x CSR: Pearson {lnn_csr_linha['Pearson']:.2f}, Spearman {lnn_csr_linha['Spearman']:.2f}).")
print(f"   Efeito da densidade (GC e e_c): NÃO DETECTADO com 9 ensaios (maior |r| do resíduo = {maior_r:.2f}; "
      f"só |r| > {r_critico:.2f} seria significativo). Isso não significa que a densidade não importe.")
print("\n5) Limitações")
print("   - Só 9 ensaios em 3 níveis de CSR (os CP 06 ficam fora do ajuste).")
print("   - O intervalo do CSR(15) cobre só a variação entre ensaios repetidos, não erros sistemáticos do equipamento.")
print("   - A altura no início do cisalhamento gravada pelo laboratório não segue sempre a mesma convenção "
      f"(efeito em gamma de até {registro['efeito em gamma (%)'].abs().max():.1f}%).")
print("   - Os ensaios repetidos (REV) foram incluídos nas médias (excluí-los muda o CSR(15) em até "
      f"{max(abs(v) for v in pct_rev.values()):.1f}%); os dois REV do CP 05 usaram amostra de "
      f"{diametro_cm.min():.0f} cm de diâmetro (os demais, {diametro_cm.max():.2f} cm), então não são réplicas exatas.")
print("   - Com 9 ensaios, a falta de correlação com a densidade significa 'não detectada', e não 'inexistente'.")
