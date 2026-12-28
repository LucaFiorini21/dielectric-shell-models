# Modelli dielettrici a shell per la citometria ad impedenza

Modelli single-shell e double-shell, fattore di Clausius-Mossotti e teoria di Maxwell per la citometria ad impedenza (MATLAB).

**Autore:** Luca Fiorini  
**Corso:** Modellazione e Simulazione di Sistemi Fisiologici (MSSF), A.A. 2025/2026, Ingegneria Medica, Università di Roma Tor Vergata

## Obiettivo

Calcolare la risposta dielettrica di beads e cellule (vitali, necrotiche, apoptotiche) con modelli single-shell e double-shell, e la permittività complessa di una sospensione con la teoria di Maxwell.

## Risultati principali

- La fase a 0.5 MHz distingue le cellule vitali (-0.243 rad) dalle necrotiche (-0.054 rad), che hanno lo stesso diametro geometrico di 18 µm.
- La formula approssimata del single-shell differisce da quella esatta al massimo di 1.1e-3.
- Per una sospensione al 10 % la conducibilità a bassa frequenza (0.857 S/m) coincide con il limite teorico per sfere isolanti.

![Mappa diametro-fase dei tipi di particella](figures/a_mappa_diametro_fase.png)

![Permittività complessa della sospensione](figures/b_eps_star_mix.png)

La descrizione completa è nella [relazione](docs/relazione.pdf).

## Come eseguire il codice

**Requisiti:** MATLAB (nessun toolbox).

Da MATLAB, partendo dalla cartella del repository:

```matlab
cd src
main_ECM_MMT
```

Le figure vengono salvate in `src/figs/`.

## Struttura

| Percorso | Contenuto |
|---|---|
| `src/main_ECM_MMT.m` | script unico con single-shell, double-shell e analisi di sensibilità |
| `figures/` | figure prodotte dal codice |
| `results/` | output dell'esecuzione |
| `docs/relazione.pdf` | relazione |

## Materiale del corso e di terzi

Non tutto il contenuto è opera dell'autore del repository:

- I parametri dielettrici e la traccia vengono dal materiale del corso (prof.ssa F. Caselli, corso MSSF).

## Riferimenti

- C. Honrado, ..., F. Caselli, *Biosensors and Bioelectronics* (2019)
- A. Irimajiri, T. Hanai, A. Inouye, *Journal of Theoretical Biology* (1979)

## Licenza

Il codice dell'autore è distribuito con licenza [MIT](LICENSE). La licenza non si applica al materiale del corso e di terzi indicato sopra, che resta dei rispettivi autori.
