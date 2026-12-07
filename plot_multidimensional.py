import sys
import unicodedata
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import colormaps
from matplotlib.colors import ListedColormap, Normalize
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler
import umap

from data_analysis import CONFIG, SAIDA, carregar_dados, finalizar
from metricas import (metrica_mean, metrica_rms, metrica_std, metrica_variance, metrica_peak,
                      metrica_peak_to_peak, metrica_sra, metrica_skewness, metrica_kurtosis,
                      metrica_crest_factor, metrica_shape_factor, metrica_impulse_factor,
                      metrica_clearance_factor, metrica_entropia, calcular_densidade_espectral_potencia,
                      metrica_centroide_espectral, metrica_espalhamento_espectral,
                      metrica_freq_dominante, metrica_planicidade_espectral)

PASTA_MD = SAIDA / "multidimensional"
CANAIS = ["F", "ax", "ay", "az"]

METRICAS_TEMPO = {"mean": metrica_mean, "rms": metrica_rms, "std": metrica_std, "variance": metrica_variance,
                  "peak": metrica_peak, "peak_to_peak": metrica_peak_to_peak, "sra": metrica_sra,
                  "skewness": metrica_skewness, "kurtosis": metrica_kurtosis,
                  "crest_factor": metrica_crest_factor, "shape_factor": metrica_shape_factor,
                  "impulse_factor": metrica_impulse_factor, "clearance_factor": metrica_clearance_factor}
METRICAS_ESPECTRO = {"centroide_espectral": metrica_centroide_espectral,
                     "espalhamento_espectral": metrica_espalhamento_espectral,
                     "freq_dominante": metrica_freq_dominante,
                     "planicidade_espectral": metrica_planicidade_espectral}

METRICAS = [*METRICAS_TEMPO, "entropia", *METRICAS_ESPECTRO]
DESCRICAO_JANELA = {"acel": "início pela aceleração, fim pela aceleração",
                    "acel_ate_forca": "início pela aceleração, fim pelo pico de força"}


def definir_janelas(ciclos_acel, ciclos_forca):
    acel = pd.DataFrame({"ciclo": ciclos_acel.index, "inicio": ciclos_acel.inicio, "fim": ciclos_acel.fim})

    # só ciclos da aceleração que têm um ciclo da força correspondente
    com_forca = ciclos_acel[ciclos_acel.ciclo_forca >= 0]
    acel_forca = pd.DataFrame({"ciclo": com_forca.index, "inicio": com_forca.inicio,
                               "fim": ciclos_forca.fim.loc[com_forca.ciclo_forca].to_numpy()})
    descartados = (acel_forca.fim <= acel_forca.inicio).sum()
    if descartados:
        print(f"acel_ate_forca: {descartados} janelas com fim da força antes do início da aceleração descartadas")
    acel_forca = acel_forca[acel_forca.fim > acel_forca.inicio]

    return {"acel": acel.reset_index(drop=True), "acel_ate_forca": acel_forca.reset_index(drop=True)}


def metricas_canal(x, fs):
    j = x[None, :].astype(np.float64)
    valores = {nome: f(j)[0] for nome, f in METRICAS_TEMPO.items()}

    # bins fixos, com a regra de Rice o n de bins mudaria com o tamanho da janela
    valores["entropia"] = metrica_entropia(j, CONFIG["n_bins_entropia"])[0]
    freqs, psd = calcular_densidade_espectral_potencia(j, fs)
    valores.update({nome: f(freqs, psd)[0] for nome, f in METRICAS_ESPECTRO.items()})
    return valores


def calcular_tabela(dados, fs, janelas):
    t, F = dados.t.to_numpy(), dados.F.to_numpy()
    sinais = {c: dados[c].to_numpy() for c in CANAIS}
    linhas = []
    for j in janelas.itertuples():
        a, b = int(j.inicio), int(j.fim)
        linha = {"ciclo": j.ciclo, "inicio": a, "fim": b, "t_inicio": t[a], "duracao_s": (b - a) / fs,
                 "F_max_kN": F[a:b].max()}
        for canal in CANAIS:
            for nome, v in metricas_canal(sinais[canal][a:b], fs).items():
                linha[f"{canal}_{nome}"] = v
        linhas.append(linha)
    return pd.DataFrame(linhas)


def carregar_tabelas(recalcular):
    caminhos = {nome: PASTA_MD / f"metricas_{nome}.csv" for nome in ("acel", "acel_ate_forca")}
    if not recalcular and all(c.exists() for c in caminhos.values()):
        return {nome: pd.read_csv(c) for nome, c in caminhos.items()}

    ciclos_acel = pd.read_csv(SAIDA / "ciclos_acel.csv", index_col="ciclo")
    ciclos_forca = pd.read_csv(SAIDA / "ciclos.csv", index_col="ciclo")
    dados, fs = carregar_dados()
    tabelas = {}
    for nome, janelas in definir_janelas(ciclos_acel, ciclos_forca).items():
        tabelas[nome] = calcular_tabela(dados, fs, janelas)
        tabelas[nome].to_csv(caminhos[nome], index=False)
        print(f"{nome}: {len(janelas)} janelas, duração {tabelas[nome].duracao_s.min() * 1000:.0f}–"
              f"{tabelas[nome].duracao_s.max() * 1000:.0f} ms")
    return tabelas


def adicionar_faixa(tab):
    ciclos_acel = pd.read_csv(SAIDA / "ciclos_acel.csv", index_col="ciclo")
    ciclos_forca = pd.read_csv(SAIDA / "ciclos.csv", index_col="ciclo")
    kf = ciclos_acel.ciclo_forca.loc[tab.ciclo].to_numpy()
    tab = tab.copy()
    tab["ciclo_forca"] = kf
    tab["faixa"] = np.where(kf >= 0, ciclos_forca.faixa.reindex(kf).to_numpy(), "sem ciclo de força")
    tab["F_pico_kN"] = ciclos_forca.F_pico_kN.reindex(kf).to_numpy()
    return tab


def paleta(nome):
    return ListedColormap(colormaps[nome](np.linspace(0.35, 1, 256)))
def grupos_faixa(sub):
    limite = CONFIG["limite_zona_kN"]
    F = sub.F_pico_kN.to_numpy()
    return [(f"pico de força < {limite:g} kN", F < limite, F, "Blues", "pico de força [kN]"),
            (f"pico de força ≥ {limite:g} kN", F >= limite, F, "Reds", "pico de força [kN]")]

def grupos_fase(sub):
    t = sub.t_inicio.to_numpy()
    inicios = [*CONFIG["fases_s"].values(), np.inf]
    paletas = ["Blues", "Reds", "Greens"]
    return [(f"fase: {nome}", (t >= inicios[k]) & (t < inicios[k + 1]), t, paletas[k % 3], "t do evento [s]")
            for k, nome in enumerate(CONFIG["fases_s"])]


def plotar_figura(embs, sub, grupos, titulo, nome_arquivo):
    fig, axs = plt.subplots(1, 2, figsize=(17, 7.5), layout="constrained")
    barras = []
    for ax, (metodo, emb) in zip(axs, embs.items()):
        for rotulo, sel, valor, cmap, rotulo_barra in grupos:
            if not sel.any():
                continue
            norma = Normalize(valor[sel].min(), valor[sel].max())
            ax.scatter(*emb[sel].T, c=valor[sel], cmap=paleta(cmap), norm=norma, s=12, lw=0)
            if ax is axs[0]:
                barras.append((rotulo, sel.sum(), norma, cmap, rotulo_barra))
        ax.set(xticks=[], yticks=[], title=NOME_METODO[metodo])
        ax.title.set_fontsize(13)
    # matplotlib empilha as barras da direita para a esquerda: inverte para ler na ordem das fases/faixas
    for rotulo, n, norma, cmap, rotulo_barra in reversed(barras):
        barra = fig.colorbar(plt.cm.ScalarMappable(norm=norma, cmap=paleta(cmap)), ax=axs, fraction=0.02, pad=0.01)
        barra.set_label(f"{rotulo} ({n} eventos)\n{rotulo_barra}", fontsize=9)
    fig.suptitle(titulo, x=0.01, ha="left", fontsize=10)
    fig.savefig(PASTA_MD / nome_arquivo, dpi=200)
    plt.close(fig)


def reduzir(X):
    X = StandardScaler().fit_transform(X)
    tsne = TSNE(n_components=2, perplexity=CONFIG["tsne_perplexidade"], init="pca",
                random_state=CONFIG["semente"]).fit_transform(X)
    um = umap.UMAP(n_neighbors=CONFIG["umap_vizinhos"], min_dist=CONFIG["umap_dist_min"],
                   random_state=CONFIG["semente"]).fit_transform(X)
    return {"tsne": tsne, "umap": um}

NOME_METODO = {"tsne": "t-SNE", "umap": "UMAP"}
COR = {"faixa": ("força do golpe", grupos_faixa), "fase": ("fase do ensaio", grupos_fase)}


def selecionar_fase(tab, fase):
    inicios = [*CONFIG["fases_s"].values(), np.inf]
    k = list(CONFIG["fases_s"]).index(fase)
    return tab[(tab.t_inicio >= inicios[k]) & (tab.t_inicio < inicios[k + 1])].reset_index(drop=True)

def slug(texto):
    return unicodedata.normalize("NFKD", texto).encode("ascii", "ignore").decode().replace(" ", "-")

def plotar_mapas(tab, nome_janela, canais, fase=None):
    colunas = [f"{c}_{m}" for c in canais for m in METRICAS]
    X = tab[colunas].replace([np.inf, -np.inf], np.nan)
    validas = X.notna().all(axis=1).to_numpy()
    X = X[validas]
    # remove colunas com desvio padrão zero (ex: kurtosis de um canal que é sempre zero)
    X = X.loc[:, X.std() > 0]         
    sub = tab[validas]
    embs = reduzir(X.to_numpy())

    base = f"mapa__janela-{nome_janela}__canais-{'+'.join(canais)}"
    if fase is not None:
        base += f"__fase-{slug(fase)}"
    for chave, (descricao_cor, grupos) in COR.items():
        titulo = f"Cor por {descricao_cor}, janela [{DESCRICAO_JANELA[nome_janela]}], dados: {', '.join(canais)}"
        if fase is not None:
            titulo += f", só eventos da fase {fase}"
        plotar_figura(embs, sub, grupos(sub), titulo, f"{base}__cor-{chave}.png")

    coords = sub[["ciclo", "ciclo_forca", "t_inicio", "duracao_s", "faixa", "F_pico_kN"]].copy()
    for metodo, emb in embs.items():
        coords[[f"{metodo}_1", f"{metodo}_2"]] = emb
    coords.to_csv(PASTA_MD / f"coordenadas__{base.removeprefix('mapa__')}.csv", index=False)


if __name__ == "__main__":
    PASTA_MD.mkdir(parents=True, exist_ok=True)
    tabelas = carregar_tabelas("--recalcular" in sys.argv)
    ignorar = CONFIG["ciclos_acel_ignorar"]

    for nome_janela, tab in tabelas.items():
        # filtra aqui (e não no cálculo) para mudar a lista no config sem precisar recalcular
        tab = adicionar_faixa(tab[~tab.ciclo.isin(ignorar)].reset_index(drop=True))
        print(f"{nome_janela}: {len(tab)} eventos ({len(ignorar)} ciclos ignorados pelo config)")

        for nome_conjunto, canais in CONFIG["conjuntos_canais"].items():
            print(f"  {nome_conjunto}")
            plotar_mapas(tab, nome_janela, canais)

        # mapas só com os eventos de uma fase
        for fase, conjuntos in CONFIG["mapas_por_fase"].items():
            sub = selecionar_fase(tab, fase)
            for nome_conjunto in conjuntos:
                print(f"  {nome_conjunto} | fase {fase}: {len(sub)} eventos")
                plotar_mapas(sub, nome_janela, CONFIG["conjuntos_canais"][nome_conjunto], fase)
