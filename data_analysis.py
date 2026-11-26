import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import colormaps
from matplotlib.colors import ListedColormap

plt.rcParams.update({"agg.path.chunksize": 10000,          # permite desenhar os 12 M pontos
                     "axes.grid": True, "grid.color": "0.9", "axes.axisbelow": True,
                     "axes.titlesize": 10, "axes.titlelocation": "left",
                     "legend.fontsize": 8, "legend.frameon": False})

PASTA = Path(__file__).resolve().parent
CONFIG = json.loads((PASTA / "config.json").read_text(encoding="utf-8"))
SAIDA = PASTA / CONFIG["pasta_resultados"] / Path(CONFIG["arquivo_dados"]).stem
ACEL = ["ax", "ay", "az"]
DEFORM = ["def_longitudinal", "def_45", "def_circunferencial"]

def finalizar(fig, nome, mostrar=False):
    fig.tight_layout()
    fig.savefig(SAIDA / nome, dpi=200)
    if mostrar:
        plt.show()
    plt.close(fig)

def carregar_dados():
    tipos = {c: np.float64 if c == "t" else np.float32 for c in CONFIG["colunas"]}
    dados = pd.read_csv(PASTA / CONFIG["arquivo_dados"], sep=r"\s+", header=None, names=CONFIG["colunas"], dtype=tipos)
    
    #frequencia de amostragem: 1 / mediana do intervalo entre os 1000 primeiros pontos
    fs = round(1 / np.median(np.diff(dados.t[:1000]))) 

    print(f"{len(dados):,} amostras\n {dados.t.iloc[-1]:.1f} segundos\n freq de amostragem = {fs:.0f} Hz\n")
    return dados, fs


def plotar_brutos(dados):
    t, cores = dados.t.to_numpy(), colormaps["tab10"].colors

    fig, axs = plt.subplots(4, 1, figsize=(13, 9), sharex=True)
    for ax in axs[2:]:
        # ax, ay, az na mesma escala
        ax.sharey(axs[1])    

    for ax, canal, cor in zip(axs, ["F", *ACEL], cores):
        ax.plot(t, dados[canal], color=cor, lw=0.5)
        ax.set_ylabel(f"{canal} [{CONFIG['unidades'][canal]}]")

    axs[-1].set_xlabel("t[s]")
    finalizar(fig, "dados_brutos_forca_acelerometro.png", mostrar=True)

    fig, axs = plt.subplots(4, 1, figsize=(13, 10), sharex=True, sharey=True)
    for ax, canal, cor in zip(axs, DEFORM, cores):
        ax.plot(t, dados[canal], color=cor, lw=0.5)
        axs[3].plot(t, dados[canal], color=cor, lw=0.5, label=canal)
        ax.set_ylabel(f"{canal} [µε]")
    axs[3].set_ylabel("deformação [µε]")
    axs[3].legend(loc="upper left")
    axs[0].set_title("Deformações")
    axs[-1].set_xlabel("t[s]")
    finalizar(fig, "dados_brutos_deformacoes.png", mostrar=True)

def media_movel(x, janela):
    h = janela // 2 # meia janela
    # soma acumulada começando em 0
    c = np.concatenate([[0.0], np.cumsum(x, dtype=np.float64)])

    i = np.arange(len(x))
    lo = np.maximum(i - h, 0) # primeiro ponto da janela
    hi = np.minimum(i + h + 1, len(x))# um depois do último ponto da janela

    #soma da janela/n pontos da janela
    media = (c[hi] - c[lo]) / (hi - lo)
    return media


def encontrar_picos(x, altura_min, distancia):
    # sinal da derivada (diferença entre pontos consecutivos)
    d = np.sign(np.diff(x))

    # maximos locais onde derivada muda de + para - ou 0 (mantem picos que ficam estaveis )
    picos = np.flatnonzero((d[:-1] > 0) & (d[1:] <= 0)) + 1  
    #só mantem picos acima do limiar definido no config
    picos = picos[x[picos] >= altura_min]
    manter = np.ones(len(picos), dtype=bool)

    # descarta picos mt proximos mantendo o mais alto
    for j in np.argsort(x[picos])[::-1]:                       
        if manter[j]:
            manter[np.abs(picos - picos[j]) < distancia] = False
            manter[j] = True
    return picos[manter]


def janela_impar(janela_s, fs):
    #garantir que a janela de calculo é ímpar
    n = int(janela_s * fs)
    if n % 2 == 0:
        n += 1
    return n


def detectar_picos(x, fs, janela_s, altura_min, distancia_s):
    x_suav = media_movel(x, janela_impar(janela_s, fs))
    return x_suav, encontrar_picos(x_suav, altura_min, int(distancia_s * fs))


def expandir_bordas(x, picos, frac_borda):
    saida = []
    for j, pico in enumerate(picos):
        limiar = frac_borda * x[pico]
        lo = picos[j - 1] if j > 0 else 0
        hi = picos[j + 1] if j + 1 < len(picos) else len(x) # prox pico ou o final do sinal

        esquerda = np.flatnonzero(x[lo:pico] < limiar) 
        direita = np.flatnonzero(x[pico:hi] < limiar)

        inicio = lo + esquerda[-1] + 1 if len(esquerda) else lo
        fim = pico + direita[0] if len(direita) else hi

        #se sobrepor com o ciclo anterior junta no mesmo ciclo
        if saida and inicio < saida[-1][1]:                     
            i0, f0, p0, lista = saida[-1]
            saida[-1] = (i0, max(f0, fim), p0 if x[p0] >= x[pico] else pico, lista + [pico])
        else:
            saida.append((inicio, fim, pico, [pico]))
    return saida

def detectar_ciclos(dados, fs):
    F = dados.F.to_numpy()
    F_suav, picos = detectar_picos(F, fs, CONFIG["janela_media_s"], CONFIG["altura_min_kN"], CONFIG["distancia_picos_s"])
    
    brutos = expandir_bordas(F_suav, picos, CONFIG["frac_borda"])
    ciclos = pd.DataFrame(brutos, columns=["inicio", "fim", "pico", "picos"])
    ciclos["n_picos"] = ciclos.picos.map(len)   # > 1 = picos unidos no mesmo ciclo
    
    ciclos = ciclos[(ciclos.fim - ciclos.inicio) / fs >= CONFIG["ciclo_min_s"]].reset_index(drop=True)

    # recorte = ciclo + margens
    fim_anterior = np.r_[0, ciclos.fim[:-1]]
    inicio_seguinte = np.r_[ciclos.inicio[1:], len(F)]

    ciclos["corte_inicio"] = np.maximum(ciclos.inicio - int(CONFIG["margem_pre_s"] * fs), fim_anterior)
    ciclos["corte_fim"] = np.minimum(ciclos.fim + int(CONFIG["margem_pos_s"] * fs), inicio_seguinte)
    
    ciclos["t_inicio"] = dados.t.to_numpy()[ciclos.inicio]
    ciclos["duracao_s"] = (ciclos.fim - ciclos.inicio) / fs
    ciclos["F_pico_kN"] = [F[i:f].max() for i, f in zip(ciclos.inicio, ciclos.fim)]   # força medida
    print(f"força: {len(picos)} picos | {len(picos) - len(brutos)} unidos | "
          f"{len(brutos) - len(ciclos)} descartados por duração | {len(ciclos)} ciclos")
    return ciclos

def janela_zoom(t, ciclos):
    t0 = CONFIG["zoom_t0_s"]
    if t0 is None:
        t0 = t[ciclos.corte_inicio.iloc[len(ciclos) // 2]] - 0.3
    return np.searchsorted(t, [t0, t0 + CONFIG["zoom_duracao_s"]])


def marcar_ciclos(ax, t, ciclos, a, b):
    """Linha contínua = início/fim do ciclo; tracejada = limites do recorte."""
    sel = ciclos[(ciclos.corte_fim > a) & (ciclos.corte_inicio < b)]
    kw = dict(transform=ax.get_xaxis_transform(), lw=0.8)
    ax.vlines(t[np.r_[sel.inicio, sel.fim - 1]], 0, 1, color="black", label="início / fim do ciclo", **kw)
    ax.vlines(t[np.r_[sel.corte_inicio, sel.corte_fim - 1]], 0, 1, color="gray", ls="--",
              label="limites do recorte", **kw)


def sobrepor_recortes(fig, ax, x, ciclos, fs, nome, cmap="Reds"):
    """Recortes sobrepostos alinhados no início do ciclo, pode ser salteado se mudar param n_sobrepostos no config"""

    #seleciona n_sobrepostos ciclos(setado no config) igualmente espaçados
    indices = np.linspace(0, len(ciclos) - 1, min(CONFIG["n_sobrepostos"], len(ciclos))).astype(int)

    cmap = ListedColormap(colormaps[cmap](np.linspace(0.35, 1, 256)))

    #normaliza o i do ciclo para gerar cores
    norma = plt.Normalize(0, len(ciclos) - 1)
    for i, c in zip(indices, ciclos.iloc[indices].itertuples()):
        tt = (np.arange(c.corte_inicio, c.corte_fim) - c.inicio) / fs
        ax.plot(tt, x[c.corte_inicio:c.corte_fim], color=cmap(norma(i)), lw=0.6)

    ax.axvline(0, color="black", lw=0.8, ls="--")
    fig.colorbar(plt.cm.ScalarMappable(norm=norma, cmap=cmap), ax=ax, label="n do ciclo", pad=0.01)
    ax.set(title=f"{nome}: {len(indices)} recortes sobrepostos", xlabel="t desde o início do ciclo [s]")


def plotar_deformacoes_sobrepostas(dados, ciclos, fs):
    fig, axs = plt.subplots(len(DEFORM), 1, figsize=(14, 12), sharex=True, sharey=True)
    for ax, canal in zip(axs, DEFORM):
        sobrepor_recortes(fig, ax, dados[canal].to_numpy(), ciclos, fs, canal, cmap="Blues")
        ax.set_ylabel(f"{canal} [µε]")
    for ax in axs[:-1]:
        ax.set_xlabel("")
    finalizar(fig, "deformacoes_sobrepostas.png")


def plotar_az_sobreposta(dados, ciclos, fs):
    fig, ax = plt.subplots(figsize=(14, 5))
    sobrepor_recortes(fig, ax, dados.az.to_numpy(), ciclos, fs, "Aceleração z", cmap="Greens")
    ax.set_ylabel(f"az [{CONFIG['unidades']['az']}]")
    finalizar(fig, "az_sobreposta.png")


def plotar_ciclos_unidos(dados, ciclos, fs, por_figura=12):
    unidos = ciclos[ciclos.n_picos > 1]
    print(f"{len(unidos)} ciclos com mais de um pico")
    if unidos.empty:
        return

    t, F = dados.t.to_numpy(), dados.F.to_numpy()
    n = janela_impar(CONFIG["janela_media_s"], fs)
    azul, vermelho = colormaps["tab10"].colors[0], colormaps["Reds"](0.8)

    for k in range(0, len(unidos), por_figura):
        grupo = unidos.iloc[k:k + por_figura]
        linhas = -(-len(grupo) // 3)    # arredonda para cima
        fig, axs = plt.subplots(linhas, 3, figsize=(15, 3.2 * linhas), squeeze=False)

        for ax, (num, c) in zip(axs.flat, grupo.iterrows()):
            a, b = c.corte_inicio, c.corte_fim
            # suavização só no recorte: igual à usada na detecção, exceto nas 2 bordas do recorte
            F_suav = media_movel(F[a:b], n)
            picos = np.array(c.picos)

            ax.plot(t[a:b], F[a:b], color="0.7", lw=0.6, label="F medida")
            ax.plot(t[a:b], F_suav, color=azul, lw=0.9, label="F suavizada")
            ax.plot(t[picos], F_suav[picos - a], "v", color=vermelho, ms=7, label="picos unidos")
            for pk in picos:
                ax.hlines(CONFIG["frac_borda"] * F_suav[pk - a], t[a], t[b - 1], color=vermelho, lw=0.7, ls=":")
            ax.vlines(t[[c.inicio, c.fim - 1]], 0, 1, transform=ax.get_xaxis_transform(), color="black", lw=0.8)
            ax.set_title(f"ciclo {num}: {c.n_picos} picos | t = {c.t_inicio:.1f} s")
            ax.set(xlabel="t [s]", ylabel="F [kN]")

        for ax in axs.flat[len(grupo):]:
            ax.set_visible(False)
        axs.flat[0].legend(loc="upper right")
        fig.suptitle(f"Ciclos com picos unidos (pontilhado = limiar de borda, {CONFIG['frac_borda']:.0%} de cada pico)",
                     x=0.01, ha="left", fontsize=10)
        finalizar(fig, f"ciclos_unidos_{k // por_figura + 1}.png")


def plotar_forca(dados, ciclos, fs):
    t, F = dados.t.to_numpy(), dados.F.to_numpy()
    cor, vermelho = colormaps["tab10"].colors[0], colormaps["Reds"](0.8)

    fig, ax = plt.subplots(figsize=(14, 4.5))
    ax.plot(t, F, color=cor, lw=0.5, label="F medida")
    ax.plot(t[ciclos.pico], ciclos.F_pico_kN, "o", ms=2.5, color=vermelho, label="pico de cada ciclo")
    ax.set(title=f"Força: {len(ciclos)} ciclos detectados", xlabel="t [s]", ylabel="F [kN]")
    ax.legend(loc="upper left")
    finalizar(fig, "forca.png", mostrar=True)

    a, b = janela_zoom(t, ciclos)
    sel = ciclos[(ciclos.pico >= a) & (ciclos.pico < b)]
    fig, ax = plt.subplots(figsize=(14, 5))
    marcar_ciclos(ax, t, ciclos, a, b)
    ax.plot(t[a:b], F[a:b], color=cor, lw=0.6, label="F medida")
    ax.plot(t[sel.pico], sel.F_pico_kN, "v", color=vermelho, ms=8, label="pico")
    ax.set(title="Zoom: ciclos recortados", xlabel="t [s]", ylabel="F [kN]")
    ax.legend(loc="upper right")
    finalizar(fig, "zoom_forca.png")

    fig, ax = plt.subplots(figsize=(14, 5))
    sobrepor_recortes(fig, ax, F, ciclos, fs, "Força")
    ax.set_ylabel("F [kN]")
    finalizar(fig, "forca_sobreposta.png")


def validar(t, valor, limites, largura, unidade, titulo, nome):
    #ultima faixa vai até o valor máximo do sinal
    limites = [*limites, np.inf]

    nomes = [f"{lo:g}–{hi:g} {unidade}" for lo, hi in zip(limites[:-2], limites[1:-1])]
    nomes += [f"{limites[-2]:g}–{valor.max():.0f} {unidade}"]

    faixa = pd.cut(valor, limites, labels=nomes, right=False).rename("faixa")
    
    fases = CONFIG["fases_s"]
    fase = pd.cut(t, [*fases.values(), np.inf], labels=list(fases), right=False).rename("fase")
    if faixa.isna().any():
        print(f"{faixa.isna().sum()} picos abaixo de {limites[0]:g} {unidade} ficaram sem faixa")

    tabela = pd.crosstab(fase, faixa, margins=True, margins_name="total")
    tabela.to_csv(SAIDA / f"{nome}.csv")

    cores = colormaps["tab10"].colors[:len(nomes)]
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 9))
    grupos = [valor[faixa == n] for n in nomes]

    ax1.hist(grupos, bins=np.arange(0, valor.max() + largura, largura), stacked=True, color=cores,
             label=[f"{n}: {len(g)}" for n, g in zip(nomes, grupos)], edgecolor="white")
    ax1.set(title=f"{titulo} (barras de {largura:g} {unidade})", xlabel=f"pico [{unidade}]", ylabel="n de picos")
    ax1.legend(loc="upper left")

    for n, cor in zip(nomes, cores):
        ax2.plot(t[faixa == n], valor[faixa == n], "o", ms=3, color=cor, label=n)
    
    ax2.set(xlabel="t[s]", ylabel=f"pico [{unidade}]")
    ax2.legend(loc="lower right")
    inicios = [*fases.values(), t.max()]

    for k, n in enumerate(fases):
        ax2.axvline(inicios[k], color="black", lw=0.8, ls="--")
        ax2.text((inicios[k] + inicios[k + 1]) / 2, 1.01, f"{n}\n{(fase == n).sum()} picos",
                 transform=ax2.get_xaxis_transform(), ha="center", va="bottom", fontsize=8)
    finalizar(fig, f"{nome}.png")
    return faixa, fase


def verificar_impactos(dados, ciclos, fs):

    t = dados.t.to_numpy()
    #desvio do az em relação a mediana aprox da gravidade 
    desvio = np.abs(dados.az.to_numpy() - np.median(dados.az))     
    limiar = CONFIG["altura_min_acel_ms2"]
    desvio_suav, picos = detectar_picos(desvio, fs, CONFIG["janela_media_acel_s"], limiar,
                                        CONFIG["distancia_picos_acel_s"])

    k = np.searchsorted(ciclos.corte_inicio, picos, side="right") - 1    # ciclo que contém o pico
    dentro = (k >= 0) & (picos < ciclos.corte_fim.to_numpy()[np.maximum(k, 0)])
    impactos = pd.DataFrame({"t_s": t[picos], "amplitude_ms2": desvio_suav[picos], "ciclo": np.where(dentro, k, -1)})
    impactos.to_csv(SAIDA / "impactos.csv", index=False)

    print(f"\nacelerômetro: {len(picos)} picos \n dentro de ciclos da força: {dentro.sum()} \n fora: {(~dentro).sum()}")

    fig, ax = plt.subplots(figsize=(14, 4.5))
    ax.plot(t, desvio, color=colormaps["tab10"].colors[1], lw=0.5, label="|az − repouso|")
    ax.plot(t[picos], desvio_suav[picos], "o", ms=2.5, color=colormaps["Reds"](0.8), label="pico detectado")
    ax.axhline(limiar, color="black", lw=0.8, ls="--", label=f"limiar {limiar:g} m/s²")
    ax.set(title=f"Acelerômetro (az): {len(picos)} picos acima de {limiar:g} m/s² "
                 f"(força: {len(ciclos)} ciclos)", xlabel="t [s]", ylabel="az [m/s²]")
    ax.legend(loc="upper left")
    finalizar(fig, "picos_pela_acel.png")
    return impactos


def trechos_acima(x, limiar, uniao):
    #mascara de borda: 1 = acima do limiar -1 = termina o trecho 
    borda = np.diff(np.r_[0, (x > limiar).astype(np.int8), 0])
    inicios, fins = np.flatnonzero(borda == 1), np.flatnonzero(borda == -1)

    if len(inicios) == 0:
        return inicios, fins
    
    separado = (inicios[1:] - fins[:-1]) >= uniao        #quando separado é True começa um trecho novo
    return inicios[np.r_[True, separado]], fins[np.r_[separado, True]]


def detectar_ciclos_acel(dados, ciclos_forca, fs):
    t = dados.t.to_numpy()
    F = dados.F.to_numpy()

    #retira mediana que é aproximadamente a gravidade
    desvio = np.abs(dados.az.to_numpy() - np.median(dados.az))
    desvio_suav, picos = detectar_picos(desvio, fs, CONFIG["janela_media_acel_s"], CONFIG["altura_min_acel_ms2"],CONFIG["distancia_picos_acel_s"])

    #janela da media mais larga para a vibração n cruzar o limiar de borda muitas x 
    envelope = media_movel(desvio, janela_impar(CONFIG["janela_envelope_acel_s"], fs))
    inicios, fins = trechos_acima(envelope, CONFIG["limiar_borda_acel_ms2"], int(CONFIG["uniao_acel_s"] * fs))

    # trecho que contém cada pico 
    k = np.searchsorted(inicios, picos, side="right") - 1
    linhas = []
    for j in np.unique(k):
        p = picos[k == j]
        linhas.append((inicios[j], fins[j], p[np.argmax(desvio_suav[p])], len(p)))
    ciclos = pd.DataFrame(linhas, columns=["inicio", "fim", "pico", "n_picos"])

    fim_anterior = np.r_[0, ciclos.fim[:-1]]
    inicio_seguinte = np.r_[ciclos.inicio[1:], len(t)]
    ciclos["corte_inicio"] = np.maximum(ciclos.inicio - int(CONFIG["margem_pre_acel_s"] * fs), fim_anterior)
    ciclos["corte_fim"] = np.minimum(ciclos.fim + int(CONFIG["margem_pos_acel_s"] * fs), inicio_seguinte)

    ciclos["t_inicio"] = t[ciclos.inicio]
    ciclos["t_pico"] = t[ciclos.pico]
    ciclos["duracao_s"] = (ciclos.fim - ciclos.inicio) / fs
    ciclos["az_pico_ms2"] = desvio_suav[ciclos.pico]
    ciclos["F_pico_kN"] = [F[a:b].max() for a, b in zip(ciclos.corte_inicio, ciclos.corte_fim)]   # no recorte

    # ciclo da força que contém o pico do acelerômetro (-1 = nenhum)
    kf = np.searchsorted(ciclos_forca.corte_inicio, ciclos.pico, side="right") - 1
    dentro = (kf >= 0) & (ciclos.pico < ciclos_forca.corte_fim.to_numpy()[np.maximum(kf, 0)])
    ciclos["ciclo_forca"] = np.where(dentro, kf, -1)

    ciclos.to_csv(SAIDA / "ciclos_acel.csv", index_label="ciclo")
    print(f"aceleração: {len(picos)} picos | {len(picos) - len(ciclos)} unidos | {len(ciclos)} ciclos | "
          f"{dentro.sum()} coincidem com ciclos da força")
    return ciclos


if __name__ == "__main__":
    SAIDA.mkdir(parents=True, exist_ok=True)
    dados, fs = carregar_dados()
    plotar_brutos(dados)

    ciclos = detectar_ciclos(dados, fs)
    ciclos["faixa"], ciclos["fase"] = validar(ciclos.t_inicio, ciclos.F_pico_kN, CONFIG["limites_faixas_kN"],
                                              CONFIG["largura_barra_kN"], "kN", "Força: picos por faixa", "validar_identificacao_picos")
    
    ciclos.drop(columns="picos").to_csv(SAIDA / "ciclos.csv", index_label="ciclo")
    plotar_forca(dados, ciclos, fs)

    #inpecionar picos q foram unidos no mesmo ciclo
    plotar_ciclos_unidos(dados, ciclos, fs)

    plotar_deformacoes_sobrepostas(dados, ciclos, fs)
    plotar_az_sobreposta(dados, ciclos, fs)

    verificar_impactos(dados, ciclos, fs)

    # ciclos pelo acelerômetro em z 
    detectar_ciclos_acel(dados, ciclos, fs)

