import numpy as np
from scipy.signal import periodogram
from scipy.stats import kurtosis, skew

def metrica_mean(janelas: np.ndarray):
    return np.mean(janelas, axis=1)

def metrica_rms(janelas: np.ndarray):
    return np.sqrt(np.mean(np.square(janelas), axis=1))

def metrica_std(janelas: np.ndarray):
    return np.std(janelas, axis=1)

def metrica_variance(janelas: np.ndarray):
    return np.var(janelas, axis=1)

def metrica_peak(janelas: np.ndarray):
    return np.max(np.abs(janelas), axis=1)

def metrica_peak_to_peak(janelas: np.ndarray):
    return np.max(janelas, axis=1) - np.min(janelas, axis=1)

def metrica_sra(janelas: np.ndarray):
    return np.mean(np.sqrt(np.abs(janelas)), axis=1) ** 2

def metrica_skewness(janelas: np.ndarray):
    return skew(janelas, axis=1)

def metrica_kurtosis(janelas: np.ndarray):
    return kurtosis(janelas, axis=1)

def metrica_crest_factor(janelas: np.ndarray):
    rms = metrica_rms(janelas)
    peak = metrica_peak(janelas)
    return np.divide(peak, rms, out=np.zeros_like(peak), where=rms != 0)

def metrica_shape_factor(janelas: np.ndarray):
    media_abs = np.mean(np.abs(janelas), axis=1)
    rms = metrica_rms(janelas)
    return np.divide(rms, media_abs, out=np.zeros_like(rms), where=media_abs != 0)

def metrica_impulse_factor(janelas: np.ndarray):
    media_abs = np.mean(np.abs(janelas), axis=1)
    peak = metrica_peak(janelas)
    return np.divide(peak, media_abs, out=np.zeros_like(peak), where=media_abs != 0)

def metrica_clearance_factor(janelas: np.ndarray):
    sra = metrica_sra(janelas)
    peak = metrica_peak(janelas)
    return np.divide(peak, sra, out=np.zeros_like(peak), where=sra != 0)

def metrica_entropia(janelas: np.ndarray, n_bins: int | None = None):

    n_janelas, n_amostras = janelas.shape
    if n_bins is None:
        n_bins = int(np.ceil(2 * n_amostras ** (1 / 3)))

    # posicao relativa de cada amostra dentro da faixa da janela (0 = min, 1 = max)
    minimo = janelas.min(axis=1, keepdims=True)
    amplitude = janelas.max(axis=1, keepdims=True) - minimo
    posicao = np.divide(janelas - minimo, amplitude, out=np.zeros_like(janelas), where=amplitude != 0)

    indice_bin = np.minimum((posicao * n_bins).astype(int), n_bins - 1)

    deslocado = indice_bin + n_bins * np.arange(n_janelas)[:, None]
    contagens = np.bincount(deslocado.ravel(), minlength=n_bins * n_janelas).reshape(n_janelas, n_bins)
    prob = contagens / n_amostras
    return -np.sum(prob * np.log(prob, out=np.zeros_like(prob), where=prob > 0), axis=1) / np.log(n_bins)

# mostra quanta potencia do sinal esta em cada frequencia (periodograma); remove a media antes do calculo
def calcular_densidade_espectral_potencia(janelas: np.ndarray, fs: float):
    return periodogram(janelas, fs=fs, axis=1, scaling="spectrum")

def _potencia_normalizada(psd: np.ndarray):
    total = psd.sum(axis=1, keepdims=True)
    return np.divide(psd, total, out=np.zeros_like(psd), where=total != 0)

# frequencia "media" do espectro, ponderada pela potencia [Hz]
def metrica_centroide_espectral(freqs: np.ndarray, psd: np.ndarray):
    return _potencia_normalizada(psd) @ freqs

# desvio padrao das frequencias em torno do centroide [Hz]
def metrica_espalhamento_espectral(freqs: np.ndarray, psd: np.ndarray):
    p = _potencia_normalizada(psd)
    centroide = p @ freqs
    return np.sqrt(np.sum(p * (freqs[None, :] - centroide[:, None]) ** 2, axis=1))

# frequencia com maior potencia [Hz]
def metrica_freq_dominante(freqs: np.ndarray, psd: np.ndarray):
    return freqs[np.argmax(psd, axis=1)]

# media geometrica / media aritmetica da potencia: ~1 = ruido branco (plano), ~0 = tons puros
def metrica_planicidade_espectral(freqs: np.ndarray, psd: np.ndarray):
    psd = psd[:, 1:]                                   # sem a componente DC (zerada pela remocao da media)
    media = psd.mean(axis=1)
    media_geo = np.exp(np.mean(np.log(psd + 1e-30), axis=1))
    return np.divide(media_geo, media, out=np.zeros_like(media), where=media != 0)
