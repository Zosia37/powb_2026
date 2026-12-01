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

- 👉 [Snakemake/README.md](Snakemake/README.md)
- 👉 [Nextflow/README.md](Nextflow/README.md)

## Porównanie obu potoków

| | Snakemake | Nextflow |
| --- | --- | --- |
| Plik potoku | `Snakefile` + `config.yml` | `main.nf` + `nextflow.config` |
| Skrypty | `scripts/` | `bin/` |
| Środowisko uruchomieniowe | Conda (`--use-conda`, `envs/*.yml`) | Apptainer (`images/*.sif`, budowane z `envs/*.yml`) |
| Wyszukiwanie BLAST | osobno dla każdej pary genom × locus (7 plików `queries/*.fna`) | jeden plik `queries.fna` z 7 loci na każdy genom |
| Łączenie wyników | osobne reguły `merge_flt` i `merge_mlst` | operator kanału `collect()` + proces `mergeres` (`exec:`) |
| Wyniki pośrednie | `output/` i `log/` | katalog roboczy `work/` (ignorowany przez git) |
| Analizowany zbiór | `Gordon_et_al_2017_raw_assemblies` (349 genomów) | `genomes_all` (100 genomów) |
| Wyniki końcowe | `output/tree.newick`, `output/tree.png` | `output/tree.nwk`, `output/tree.png` |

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

## Wyniki

Na obu rycinach po lewej jest drzewo NJ typów sekwencyjnych. Zielone liczby to długości gałęzi, czyli odległości ewolucyjne. Po prawej jest wykres słupkowy z liczbą genomów należących do każdego ST.

### Snakemake – 349 genomów (Gordon i wsp., 2017)

![Drzewo MLST – Snakemake](Snakemake/output/tree.png)

**Rycina 1.** 8 typów sekwencyjnych. Zdecydowanie najliczniejszy jest ST-8 (204 genomy), a za nim ST-22 (57) i ST-228 (50). ST-8 grupuje się z ST-2021, co jest zgodne z ich przynależnością do kompleksu klonalnego CC8. Pełne omówienie i porównanie z publikacją jest w [Snakemake/README.md](Snakemake/README.md).

### Nextflow – 100 genomów (`genomes_all`)

![Drzewo MLST – Nextflow](Nextflow/output/tree.png)

**Rycina 2.** 9 typów sekwencyjnych. Najliczniejsze są ST-8 i ST-22, a za nimi ST-5. ST-8 grupuje się z ST-239, a ST-1 z ST-5. Wynik jest zgodny z wynikiem wzorcowym z prezentacji do zadania.

Na obu drzewach odległości są bardzo małe (< 0,01), bo loci MLST to silnie konserwatywne fragmenty genów metabolizmu podstawowego.
