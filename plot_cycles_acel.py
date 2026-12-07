import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import colormaps
from data_analysis import CONFIG, SAIDA, DEFORM, carregar_dados

PASTA_PLOTS = SAIDA / "ciclos_acel"
CORES = colormaps["tab10"].colors
COR = {"az": CORES[2], "F": CORES[0], "def_longitudinal": CORES[1], "def_45": CORES[4],
       "def_circunferencial": CORES[3]}

def marcar_ciclo_forca(ax, t, tt, cf):
    cor = CORES[5]
    t_ini, t_fim, t_pico = t[int(cf.inicio)], t[int(cf.fim) - 1], t[int(cf.pico)]
    # marca o início e o fim do ciclo da força
    rotulo = "início / fim do ciclo (força)"
    for tx in (t_ini, t_fim):
        if tt[0] <= tx <= tt[-1]:
            ax.axvline(tx, color=cor, lw=1.2, ls=":", label=rotulo)
            rotulo = None

    rotulo_pico = f"pico (força) = {cf.F_pico_kN:.0f} kN"

    #se o pico da força estiver no recorte escreve o valor
    if tt[0] <= t_pico <= tt[-1]:
        ax.plot(t_pico, cf.F_pico_kN, "v", color="red", ms=8, label=rotulo_pico)
    else:
        ax.text(0.99, 0.03, f"pico da força fora do recorte: t = {t_pico:.3f} s ({cf.F_pico_kN:.0f} kN)",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=9, color="black")

def plotar_ciclo(fig, axs, dados, num, c, cf=None):
    a, b = int(c.corte_inicio), int(c.corte_fim)
    t = dados.t.to_numpy()
    tt = t[a:b]
    t_ini, t_fim = t[int(c.inicio)], t[int(c.fim) - 1]
    un = CONFIG["unidades"]

    for ax in axs:
        ax.cla()
        # margens do recorte sombreadas
        ax.axvspan(tt[0], t_ini, color="0.85", lw=0, label="margem do recorte")
        ax.axvspan(t_fim, tt[-1], color="0.85", lw=0)
        ax.axvline(t_ini, color="black", lw=0.9, ls="--", label="início / fim do ciclo")
        ax.axvline(t_fim, color="black", lw=0.9, ls="--")

    ax_az, ax_F, ax_def = axs
    ax_az.plot(tt, dados.az.to_numpy()[a:b], color=COR["az"], lw=0.7, label="az")
    ax_az.plot(t[int(c.pico)], dados.az.to_numpy()[int(c.pico)], "v", color="red", ms=7, label="pico de impacto")
    ax_az.set_ylabel(f"az [{un['az']}]")

    ax_F.plot(tt, dados.F.to_numpy()[a:b], color=COR["F"], lw=0.8, label="F")
    ax_F.set_ylabel(f"F [{un['F']}]")
    if cf is not None:
        marcar_ciclo_forca(ax_F, t, tt, cf)

    for canal in DEFORM:
        ax_def.plot(tt, dados[canal].to_numpy()[a:b], color=COR[canal], lw=0.8, label=canal)
    ax_def.set_ylabel("deformação [µε]")
    ax_def.set_xlabel("t [s]")
    ax_def.set_xlim(tt[0], tt[-1])
    ax_def.ticklabel_format(axis="x", useOffset=False)   

    for ax in axs:
        ax.legend(loc="upper right", ncols=2)

    forca = f"ciclo da força {int(c.ciclo_forca)}" if c.ciclo_forca >= 0 else "sem ciclo da força"
    ax_az.set_title(f"ciclo {num} | t = {c.t_inicio:.3f} s | duração = {c.duracao_s * 1000:.0f} ms | "
                    f"{int(c.n_picos)} pico(s) | |az| pico = {c.az_pico_ms2:.0f} m/s² | "
                    f"F máx = {c.F_pico_kN:.0f} kN")
    # ciclos marcados para ignorar no config vão para a subpasta remover
    pasta = PASTA_PLOTS / "remover" if num in CONFIG["ciclos_acel_ignorar"] else PASTA_PLOTS
    fig.savefig(pasta / f"{num:04d}.png", dpi=100)


if __name__ == "__main__":
    ciclos = pd.read_csv(SAIDA / "ciclos_acel.csv", index_col="ciclo")
    ciclos_forca = pd.read_csv(SAIDA / "ciclos.csv", index_col="ciclo")
    (PASTA_PLOTS / "remover").mkdir(parents=True, exist_ok=True)
    dados, fs = carregar_dados()

    # uma figura reaproveita em todos os ciclos
    fig, axs = plt.subplots(3, 1, figsize=(18,11), sharex=True, layout="constrained")
    for i, (num, c) in enumerate(ciclos.iterrows()):
        cf = ciclos_forca.loc[int(c.ciclo_forca)] if c.ciclo_forca >= 0 else None
        plotar_ciclo(fig, axs, dados, num, c, cf)
        if i % 100 == 0:
            print(f"{i}/{len(ciclos)}")
    plt.close(fig)