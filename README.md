# Potoki obliczeniowe w bioinformatyce (POwB 2026)

**Anastasiya Pautarak i Zofia Sikorska**

Repozytorium zawiera dwa zadania z przedmiotu *Potoki obliczeniowe w bioinformatyce* (WBT-BINF2-1.15, UJ). Oba realizują tę samą analizę w dwóch systemach do budowy potoków: **Snakemake** i **Nextflow**.

## Wspólny cel obu zadań

Potoki wykonują typowanie MLST (*multilocus sequence typing*) genomów *Staphylococcus aureus*:

1. **BLAST:** wyszukanie fragmentów 7 genów MLST (`arcC`, `aroE`, `glpF`, `gmk`, `pta`, `tpi`, `yqiL`) w złożeniach genomów.
2. **Filtrowanie:** zachowanie trafień o 100% pokryciu zapytania i długości równej długości zapytania.
3. **MLST:** identyfikacja numerów alleli i przypisanie typu sekwencyjnego (ST) na podstawie bazy PubMLST (`alleles.fna`, `bigsdb.tsv`). `ST = -1` oznacza brak jednoznacznego przypisania.
4. **Agregacja:** połączenie wyników wszystkich genomów w jedną tabelę.
5. **Unikalne sekwencje:** po jednej połączonej sekwencji 7 loci na każdy ST, użytej jako dopasowanie wielosekwencyjne (MSA).
6. **Drzewo:** drzewo filogenetyczne metodą przyłączania sąsiada (NJ) z wykresem słupkowym liczby genomów w każdym ST.

## Zawartość repozytorium

```text
.
├── Snakemake/   # zadanie POwB_05 – potok Snakemake + środowiska Conda
│   └── README.md
├── Nextflow/    # zadanie POwB_08 – potok Nextflow + kontenery Apptainer
│   └── README.md
└── .gitignore
```

Szczegółowy opis każdego potoku (etapy, struktura folderów, uruchomienie, wyniki) jest w osobnych plikach:

- [Snakemake/README.md](Snakemake/README.md)
- [Nextflow/README.md](Nextflow/README.md)

## Szybkie uruchomienie

**Snakemake** (w folderze `Snakemake/`):

```bash
conda env create -f envs/powb-snake.yml
conda activate powb-snake
snakemake --use-conda --cores 4
```

**Nextflow** (w folderze `Nextflow/`, wymagane obrazy `images/powb-blast.sif` i `images/powb-python.sif`):

```bash
conda env create -f envs/powb-next.yml
conda activate powb-next
nextflow run main.nf -resume -output-dir output
```
