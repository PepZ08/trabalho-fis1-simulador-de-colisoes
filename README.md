# Simulação de Colisões — "bolas de sinuca"

Simulação 2D de colisões elásticas entre esferas, em Python com `pygame`.

## Como rodar

```bash
pip install pygame
python simulacao.py                       # parâmetros padrão
python simulacao.py --config config.json  # parâmetros do arquivo
python simulacao.py --n 40 --vel_media 250 --dt 0.004   # pela linha de comando
```

Teclas: **ESPAÇO** pausa, **R** reinicia com novo sorteio, **ESC** sai.

### Versão 3D

```bash
python simulacao_3d.py
python simulacao_3d.py --n 40 --lado 500 --vel_media 200
```

Esferas dentro de um cubo, com posições (x, y, z) e velocidades (vx, vy, vz). Arraste o mouse ou use as setas para girar a câmera; **A** liga/desliga a rotação automática, **S** liga/desliga o som. Para dar profundidade: chão quadriculado, sombras no chão, esferas sombreadas e neblina. Para dar sensação de colisão: as bolas piscam, aparece um anel de impacto e toca um som proporcional à força da batida (os efeitos não alteram a física). Em 3D a massa é proporcional a r³ (volume). O desenho usa projeção em perspectiva feita no próprio código e o "algoritmo do pintor" (desenha primeiro as bolas mais distantes).

## Parâmetros

| Parâmetro | Significado | Padrão |
|---|---|---|
| `n` | número de esferas | 20 |
| `largura`, `altura` | tamanho da janela (px) | 900 × 600 |
| `raio_min`, `raio_max` | faixa dos raios sorteados | 12 – 28 |
| `vel_media` | velocidade média inicial (px/s) | 150 |
| `dt` | intervalo de tempo da integração (s) | 0.005 |
| `passos_por_quadro` | passos de `dt` por quadro desenhado | 4 |
| `fps` | quadros por segundo | 60 |
| `semente` | semente do sorteio (repetir a mesma simulação) | aleatória |

## Algoritmo

1. Sorteia N posições (sem sobreposição) e N velocidades aleatórias.
2. A cada `dt`: `x += vx*dt`, `y += vy*dt`.
3. Parede: recoloca a bola encostada e inverte a componente da velocidade perpendicular.
4. Esferas: se `distância < r1 + r2`, separa as bolas ao longo da normal e aplica a colisão elástica:
   `v1' = v1 − 2m2/(m1+m2) · [(v1−v2)·n] n` e `v2' = v2 + 2m1/(m1+m2) · [(v1−v2)·n] n`.
5. A energia cinética total aparece na tela para mostrar que se conserva.
