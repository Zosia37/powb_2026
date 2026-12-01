# Potoki obliczeniowe w bioinformatyce

**Anastasiya Pautarak i Zofia Sikorska**

Projekt realizuje zadanie POwB_08 (Nextflow): zautomatyzowane typowanie MLST (*multilocus sequence typing*) genomów *Staphylococcus aureus* oraz przedstawienie pokrewieństwa między wykrytymi typami sekwencyjnymi (ST). Jest to odpowiednik potoku Snakemake z zajęć nr 4 (folder `../Snakemake`), napisany w Nextflow z użyciem kontenerów Apptainer.

## Cel zadania

Potok wyszukuje fragmenty siedmiu genów MLST w złożeniach genomów, identyfikuje allele, przypisuje ST, a następnie tworzy drzewo metodą przyłączania sąsiada (*neighbour joining*, NJ) wraz z wykresem liczby genomów w każdym ST. Analizowane loci to `arcC`, `aroE`, `glpF`, `gmk`, `pta`, `tpi` i `yqiL`.

W porównaniu z wersją Snakemake architektura jest uproszczona:

- każdy genom jest przeszukiwany jednym plikiem `input/queries.fna`, zawierającym sekwencje wszystkich 7 loci (allele nr 1), więc wyniki BLAST są od razu zagregowane względem genomów;
- wyniki MLST wszystkich genomów są zbierane operatorem kanału `collect()` i łączone w procesie `mergeres` (blok `exec:`, bez osobnego skryptu).

Numery alleli i ST są ustalane na podstawie lokalnych plików bazy [PubMLST](https://pubmlst.org): `input/alleles.fna` i `input/bigsdb.tsv`. Połączone sekwencje loci mają jednakową długość, więc służą bezpośrednio jako dopasowanie wielosekwencyjne (MSA).

## Etapy potoku

| Proces | Kontener | Działanie | Wynik |
| --- | --- | --- | --- |
| `blastn` | `powb-blast.sif` | Wyszukiwanie 7 loci w każdym genomie (E-value `0.01`); kolumny: `qseqid qlen sseqid length qcovs pident evalue sseq`. Puste wyniki są odrzucane. | `blastn_{asmid}.tsv` |
| `filtres` | `powb-python.sif` | `bin/filter.py`: zachowanie trafień o pokryciu zapytania 100% i długości dopasowania równej długości zapytania. | `filter_{asmid}.tsv` |
| `mlst` | `powb-python.sif` | `bin/mlst.py`: identyfikacja alleli i przypisanie ST. | `mlst_{asmid}.tsv` |
| `mergeres` | — (`exec:`) | Połączenie tabel MLST wszystkich genomów (jeden nagłówek). | `merged.tsv` |
| `unique` | `powb-python.sif` | `bin/unique.py`: unikalne połączone sekwencje (jedna na ST) w formacie FASTA. | `unique.fna` |
| `tree` | `powb-python.sif` | `bin/tree.py`: drzewo NJ dla oznaczonych ST + wykres słupkowy liczby genomów w każdym ST. | `tree.nwk`, `tree.png` |

Tabela MLST ma kolumny `asmid`, `ST` i `mergedseq`. Wartość `ST = -1` oznacza brak jednoznacznego przypisania (liczba alleli różna od 7 albo allel nieobecny w bazie). Takie rekordy są pomijane przy budowie drzewa.

Do folderu `output/` publikowane są tylko pliki końcowe: `tree.nwk` i `tree.png`. Wyniki pośrednie zostają w katalogu roboczym `work/`.

## Zawartość folderu

```text
.
├── main.nf              # procesy i workflow
├── nextflow.config      # parametry, Apptainer, executor, raporty
├── bin/                 # filter.py, mlst.py, unique.py, tree.py
├── envs/                # definicje środowisk Conda (Nextflow + listy paczek do obrazów)
├── images/              # obrazy Apptainera *.sif (nie są w repozytorium, patrz niżej)
├── input/
│   ├── queries.fna      # 7 zapytań (allele nr 1) w jednym pliku
│   ├── queries/         # te same zapytania w osobnych plikach
│   ├── alleles.fna      # sekwencje referencyjnych alleli
│   └── bigsdb.tsv       # profile alleliczne i numery ST
├── genomes_test/        # 10 genomów testowych
├── genomes_all/         # 100 genomów docelowych
├── output/              # tree.nwk, tree.png
└── reports/             # report.html, timeline.html
```

Pliki genomów mają format skompresowanego FASTA (`.fna.gz`). Nazwa pliku bez rozszerzenia jest identyfikatorem `asmid`.

## Wymagania

- Nextflow 25.10 (potok używa składni typowanej: `nextflow.enable.types = true`, `record(...)`),
- Apptainer,
- Conda (do instalacji Nextflow i budowy obrazów).

## Uruchomienie

Wszystkie polecenia wykonuj w folderze `Nextflow/`.

1. Utwórz i aktywuj środowisko z Nextflow:

   ```bash
   conda env create -f envs/powb-next.yml
   conda activate powb-next
   ```

2. Zbuduj obrazy Apptainera z list paczek w `envs/` (pliki `*.sif` są w `.gitignore`, więc trzeba je zbudować lokalnie). Przykładowo dla każdego pliku `envs/powb-blast.yml` i `envs/powb-python.yml` utwórz definicję obrazu z micromamba, która instaluje środowisko z danego pliku YAML, i zbuduj ją:

   ```bash
   mkdir -p images
   apptainer build images/powb-blast.sif  powb-blast.def
   apptainer build images/powb-python.sif powb-python.def
   ```

3. Uruchom potok:

   ```bash
   nextflow run main.nf
   ```

   Domyślnie analizowany jest zbiór `genomes_all`. Parametry można nadpisać z linii poleceń, np. dla genomów testowych:

   ```bash
   nextflow run main.nf --genomesDir genomes_test
   ```

   Ponowne uruchomienie z `-resume` korzysta z wyników zapisanych w `work/`.

### Parametry (`nextflow.config`)

| Parametr | Domyślnie | Opis |
| --- | --- | --- |
| `query` | `input/queries.fna` | zapytania BLAST |
| `genomesDir` | `genomes_all` | folder z genomami `*.fna.gz` |
| `qcovs` | `100` | minimalne pokrycie zapytania (%) |
| `allelesdb` | `input/alleles.fna` | sekwencje alleli PubMLST |
| `mlstdb` | `input/bigsdb.tsv` | profile ST PubMLST |

Profil `standard` używa lokalnego executora z 30 rdzeniami (`executor.cpus = 30`). Na słabszym komputerze zmniejsz tę wartość.

## Wyniki

- `output/tree.nwk` – drzewo NJ w formacie Newick,
- `output/tree.png` – wizualizacja drzewa z wykresem słupkowym liczby genomów w każdym ST,
- `reports/report.html` i `reports/timeline.html` – raport wykonania i oś czasu Nextflow.

Pomoc dla skryptów jest dostępna przez opcję `--help`, np.:

```bash
apptainer exec images/powb-python.sif bin/filter.py --help
```
