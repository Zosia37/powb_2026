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
   nextflow run main.nf -resume -output-dir output
   ```

   - `-resume` – ponowne uruchomienie korzysta z wyników zapisanych w `work/` i wykonuje tylko te zadania, które się zmieniły,
   - `-output-dir output` – pliki końcowe są publikowane (kopiowane, `workflow.output.mode = 'copy'`) do folderu `output/`.

   Domyślnie analizowany jest zbiór `genomes_all`. Parametry można nadpisać z linii poleceń, np. dla genomów testowych:

   ```bash
   nextflow run main.nf -resume -output-dir output --genomesDir genomes_test
   ```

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

### Drzewo MLST dla 100 genomów (`genomes_all`)

![Drzewo NJ typów sekwencyjnych (ST) z wykresem liczby genomów](output/tree.png)

**Rycina 1.** Drzewo filogenetyczne typów sekwencyjnych (ST) *S. aureus* skonstruowane metodą przyłączania sąsiada (NJ) na podstawie połączonych sekwencji 7 loci MLST, dla 100 genomów z folderu `genomes_all`.

- **Lewy panel:** drzewo NJ dla 9 oznaczonych ST (ST-1, ST-5, ST-8, ST-22, ST-30, ST-45, ST-59, ST-239, ST-398). Zielone liczby nad gałęziami to ich długości (odległość ewolucyjna, czyli odsetek różniących się pozycji), a oś pod drzewem pokazuje skalę odległości. Genomy z `ST = -1` (bez jednoznacznego przypisania) są pominięte.
- **Prawy panel:** wykres słupkowy z liczbą genomów należących do każdego ST. Najliczniejsze są ST-8 i ST-22, a za nimi ST-5. ST-45, ST-239 i ST-30 reprezentuje tylko kilka genomów.
- **Interpretacja:** blisko spokrewnione ST łączą się w grupy, np. ST-8 z ST-239 i ST-1 z ST-5. Odległości są bardzo małe (< 0,01), bo loci MLST to silnie konserwatywne fragmenty genów metabolizmu podstawowego.

Drzewo w formacie Newick (`output/tree.nwk`):

```text
((ST-30:0.00252,(((ST-1:0.00204,ST-5:0.00141)Inner2:0.00122,(ST-239:0.00076,ST-8:0.00018)Inner1:0.00191)Inner3:0.00084,ST-22:0.00481)Inner4:0.00234)Inner6:0.00015,(ST-398:0.00333,ST-59:0.00451)Inner5:0.00093,ST-45:0.00252)Inner7:0.00000;
```

Wynik jest zgodny z wynikiem wzorcowym z prezentacji do zadania (slajd 14, `genomes_mlst`): ten sam zestaw ST, ta sama topologia drzewa i podobne liczebności.

Pomoc dla skryptów jest dostępna przez opcję `--help`, np.:

```bash
apptainer exec images/powb-python.sif bin/filter.py --help
```
