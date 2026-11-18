# Projeto prensa: análise dos dados de forjamento

O script `data_analysis.py` lê o arquivo de aquisição (força, acelerômetro e extensômetros) e faz o seguinte:
1. detecta os ciclos da prensa pela força;
2. recorta cada ciclo;
3. classifica os picos por faixa de força e por fase do ensaio;
4. confere os impactos vistos pelo acelerômetro.

## Variáveis do `config.json`

Os tempos são sempre configurados **em segundos**. O script converte para número de amostras usando a frequência de amostragem `fs`, calculada a partir da coluna de tempo do próprio arquivo (`n_amostras = tempo_s × fs`).

### Arquivo e formato dos dados

| Variável | Exemplo | O que é |
|---|---|---|
| `arquivo_dados` | `"../Forjamento_H13/H13_D14mm_05_12_2025.txt"` | Caminho do arquivo de aquisição, relativo à pasta do script. Deve ser texto com colunas separadas por espaço e sem cabeçalho. |
| `pasta_resultados` | `"results"` | Pasta onde ficam as saídas. Dentro dela é criada uma subpasta com o nome do arquivo de dados, para os resultados de ensaios diferentes não se misturarem. |
| `colunas` | `["t", "ax", ..., "F"]` | Nome de cada coluna do arquivo, **na ordem em que aparecem**. O código espera os nomes `t`, `ax`, `ay`, `az`, `def_longitudinal`, `def_45`, `def_circunferencial` e `F`. |
| `unidades` | `{"F": "kN", ...}` | Unidade de cada canal, usada só nos rótulos dos gráficos. Não converte nada. |

### Detecção dos ciclos pela força

A força é suavizada por uma média móvel. Em seguida o script procura os picos e expande cada pico para os lados até a força cair, o que define o início e o fim de cada ciclo.

| Variável | Exemplo | O que é |
|---|---|---|
| `janela_media_s` | `0.01` | Largura da janela da **média móvel** aplicada à força, em s. Uma janela maior suaviza mais e remove mais ruído, mas achata picos estreitos. O tamanho em amostras é sempre ajustado para ímpar, para a janela ficar centrada. |
| `altura_min_kN` | `20.0` | **Força mínima** para um pico contar como ciclo. Picos da força suavizada abaixo desse valor são ignorados (ruído, toques leves). |
| `distancia_picos_s` | `0.5` | **Distância mínima entre picos**, em s. Se dois picos estão mais próximos que isso, só o mais alto é mantido. Deve ser um pouco menor que o intervalo entre golpes da prensa. |
| `frac_borda` | `0.03` | Define onde o ciclo começa e termina, como **fração do pico**. Com `0.03`, o ciclo vai do ponto em que a força suavizada passa de 3% do pico até o ponto em que volta a ficar abaixo disso. Ciclos que se sobrepõem são unidos em um só. |
| `ciclo_min_s` | `0.10` | **Duração mínima** de um ciclo, em s. Ciclos mais curtos são descartados, porque geralmente são espúrios. |

### Recorte dos ciclos

| Variável | Exemplo | O que é |
|---|---|---|
| `margem_pre_s` | `0.05` | Tempo incluído **antes** do início de cada ciclo no recorte, em s. |
| `margem_pos_s` | `0.10` | Tempo incluído **depois** do fim de cada ciclo no recorte, em s. |

As margens nunca invadem o ciclo vizinho: o recorte é limitado pelo fim do ciclo anterior e pelo início do seguinte.

### Picos do acelerômetro (impactos)

O script usa o desvio `|az − mediana(az)|`. A mediana é o nível de repouso, que inclui a gravidade e o viés do sensor. Sobre esse desvio ele aplica a mesma lógica da força: média móvel, depois picos acima de um limiar. No fim, confere quantos impactos caem dentro dos ciclos detectados pela força.

| Variável | Exemplo | O que é |
|---|---|---|
| `janela_media_acel_s` | `0.001` | Largura da média móvel aplicada ao desvio do `az`, em s. É menor que a da força porque os impactos são muito mais rápidos. |
| `altura_min_acel_ms2` | `30` | **Limiar** do desvio, em m/s². Picos abaixo dele não contam como impacto. |
| `distancia_picos_acel_s` | `0.5` | Distância mínima entre dois impactos, em s (mesma lógica de `distancia_picos_s`). |

### Validação: faixas de força e fases do ensaio

Cada ciclo é classificado pela força de pico (faixa) e pelo instante em que começou (fase). O resultado é um histograma e uma tabela cruzada fase × faixa.

| Variável | Exemplo | O que é |
|---|---|---|
| `limites_faixas_kN` | `[30, 60, 230, 280]` | Limites das **faixas de força de pico**, em kN. Cada valor é o início de uma faixa: 30–60, 60–230, 230–280 e 280–máximo. Picos abaixo do primeiro limite ficam sem faixa, e o script avisa quantos são. |
| `largura_barra_kN` | `10` | Largura de cada barra do histograma de picos, em kN. |
| `fases_s` | `{"baixa amplitude": 0, "força máxima": 680, "ruptura": 1250}` | **Fases do ensaio**: nome → instante de início, em s. Cada fase vai do seu início até o início da próxima, e a última vai até o fim do registro. |

### Gráficos

| Variável | Exemplo | O que é |
|---|---|---|
| `zoom_t0_s` | `null` | Instante inicial dos gráficos de zoom, em s. Com `null`, o zoom é posicionado automaticamente perto do ciclo do meio do ensaio. |
| `zoom_duracao_s` | `6.0` | Duração da janela de zoom, em s. |
| `n_sobrepostos` | `150` | Quantos recortes de ciclo desenhar sobrepostos nos gráficos de força, deformações e az. Eles são escolhidos igualmente espaçados ao longo do ensaio, e a cor indica o número do ciclo. |
| `dpi` | `200` | Resolução das figuras salvas. |
