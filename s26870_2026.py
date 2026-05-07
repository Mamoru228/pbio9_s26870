# 26870, 2026-05-07
# Program generuje pseudolosowe sekwencje DNA, zapisuje je do pliku FASTA,
# oblicza statystyki nukleotydow, wstawia imie uzytkownika i dodaje funkcje dodatkowe

import random

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

COMPLEMENT_MAP = {"A": "T", "C": "G", "G": "C", "T": "A", "a": "t", "c": "g", "g": "c", "t": "a"}


def validate_positive_int(prompt: str, min_val: int = 1, max_val: int = 100_000) -> int:
    """Pobiera od użytkownika liczbę całkowitą z zakresu.
    Przy błędzie pyta ponownie"""
    while True:
        text = input(prompt)
        try:
            number = int(text)
        except ValueError:
            print(f"Błąd: wartość musi być liczbą całkowitą z zakresu [{min_val}, {max_val}]")
            continue

        if min_val <= number <= max_val:
            return number

        print(f"Błąd: wartość musi być liczbą całkowitą z zakresu [{min_val}, {max_val}]")


def generate_sequence(length: int) -> str:
    """Zwraca losową sekwencję DNA o zadanej długości"""
    letters = ["A", "C", "G", "T"]
    result = []
    for _ in range(length):
        result.append(random.choice(letters))
    return "".join(result)


def calculate_stats(sequence: str) -> dict:
    """Zwraca słownik ze statystykami sekwencji.
    Klucze: A, C, G, T oraz GC"""
    counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    total = 0

    for ch in sequence:
        if ch in counts:
            counts[ch] += 1
            total += 1

    if total == 0:
        return {"A": 0.0, "C": 0.0, "G": 0.0, "T": 0.0, "GC": 0.0}

    a = round(counts["A"] * 100 / total, 2)
    c = round(counts["C"] * 100 / total, 2)
    g = round(counts["G"] * 100 / total, 2)
    t = round(counts["T"] * 100 / total, 2)
    gc = round((counts["G"] + counts["C"]) * 100 / total, 2)

    return {"A": a, "C": c, "G": g, "T": t, "GC": gc}


def insert_name(sequence: str, name: str) -> str:
    """Wstawia imię w losową pozycję sekwencji (małymi literami)"""
    name = name.lower()
    pos = random.randint(0, len(sequence))
    return sequence[:pos] + name + sequence[pos:]


def format_fasta(seq_id: str, description: str, sequence: str, line_width: int = 80) -> str:
    """Formatuje rekord FASTA i zwraca go jako string"""
    if description:
        header = ">" + seq_id + " " + description
    else:
        header = ">" + seq_id

    lines = []
    i = 0
    # Lamanie sekwencji na stalej szerokosci linii (domyslnie 80)
    while i < len(sequence):
        lines.append(sequence[i:i + line_width])
        i += line_width

    return header + "\n" + "\n".join(lines) + "\n"


def complement(sequence: str) -> str:
    """Zwraca nić komplementarną sekwencji DNA"""
    out = []
    for ch in sequence:
        out.append(COMPLEMENT_MAP.get(ch, ch))
    return "".join(out)


def reverse_complement(sequence: str) -> str:
    """Zwraca nić odwrotnie komplementarną"""
    return complement(sequence)[::-1]


def transcribe(sequence: str) -> str:
    """Przepisuje DNA na mRNA (T -> U, t -> u)"""
    return sequence.replace("T", "U").replace("t", "u")


def translate(sequence: str) -> str:
    """Tłumaczy DNA na białko do pierwszego kodonu STOP"""
    clean = ""
    # Male litery pochodzace z imienia pomijamy przy analizie biologicznej
    for ch in sequence:
        if ch.isupper():
            clean += ch

    protein = []
    i = 0
    while i + 2 < len(clean):
        codon = clean[i:i + 3]
        aa = CODON_TABLE.get(codon, "?")
        if aa == "*":
            break
        protein.append(aa)
        i += 3

    return "".join(protein)


def find_orfs(sequence: str, min_length: int = 100) -> list:
    """Szuka ORF od ATG do najbliższego STOP w 3 ramach odczytu"""
    stop_codons = {"TAA", "TAG", "TGA"}
    clean = ""
    # ORF szukamy tylko w nukleotydach, bez wstawionego imienia
    for ch in sequence:
        if ch.isupper():
            clean += ch

    results = []

    for frame in range(3):
        i = frame
        while i + 2 < len(clean):
            codon = clean[i:i + 3]
            if codon != "ATG":
                i += 3
                continue

            start = i
            j = i + 3
            found_stop = False

            while j + 2 < len(clean):
                stop = clean[j:j + 3]
                if stop in stop_codons:
                    length = j + 3 - start
                    if length >= min_length:
                        results.append({
                            "start": start + 1,
                            "end": j + 3,
                            "length": length,
                            "frame": frame + 1,
                        })
                    i = j + 3
                    found_stop = True
                    break
                j += 3

            if not found_stop:
                i += 3

    results.sort(key=lambda x: x["start"])
    return results


def main():
    length = validate_positive_int("Podaj długość sekwencji: ")

    while True:
        seq_id = input("Podaj ID sekwencji: ").strip()
        if not seq_id:
            print("Błąd: ID sekwencji nie może być puste")
            continue
        if any(ch.isspace() for ch in seq_id):
            print("Błąd: ID sekwencji nie może zawierać białych znaków")
            continue
        break

    description = input("Podaj opis sekwencji (opcjonalny, Enter aby pominąć): ").strip()

    while True:
        name = input("Podaj imię: ").strip()
        if name:
            break
        print("Błąd: imię nie może być puste")

    sequence = generate_sequence(length)
    stats = calculate_stats(sequence)
    sequence_with_name = insert_name(sequence, name)

    filename = f"{seq_id}.fasta"
    with open(filename, "w", encoding="utf-8") as f:
        f.write(format_fasta(seq_id, description, sequence_with_name))

    print(f"\nSekwencja zapisana do pliku: {filename}")
    print(f"\nStatystyki sekwencji (n={length}):")
    print(f"  A: {stats['A']:.2f}%")
    print(f"  C: {stats['C']:.2f}%")
    print(f"  G: {stats['G']:.2f}%")
    print(f"  T: {stats['T']:.2f}%")
    print(f"  GC-content: {stats['GC']:.2f}%")

    print("\n--- Nić komplementarna i odwrotnie komplementarna ---")
    comp_with_name = insert_name(complement(sequence), name)
    rev_comp_with_name = insert_name(reverse_complement(sequence), name)

    with open(filename, "a", encoding="utf-8") as f:
        f.write(format_fasta(f"{seq_id}_comp", "nić komplementarna", comp_with_name))
        f.write(format_fasta(f"{seq_id}_revcomp", "nić odwrotnie komplementarna", rev_comp_with_name))

    print(f"  Dodano rekordy: {seq_id}_comp i {seq_id}_revcomp do pliku {filename}")

    print("\n--- Transkrypcja in silico (DNA -> mRNA) ---")
    mrna_seq = transcribe(sequence_with_name)
    with open(filename, "a", encoding="utf-8") as f:
        f.write(format_fasta(f"{seq_id}_mRNA", "sekwencja mRNA (transkrypcja)", mrna_seq))

    print(f"  Dodano rekord: {seq_id}_mRNA do pliku {filename}")
    print(f"  mRNA (pierwsze 60 nt): {mrna_seq[:60]}")

    print("\n--- Translacja in silico (DNA -> białko) ---")
    protein_seq = translate(sequence)

    if protein_seq:
        with open(filename, "a", encoding="utf-8") as f:
            f.write(format_fasta(f"{seq_id}_protein", "sekwencja białkowa (translacja)", protein_seq))
        print(f"  Długość białka: {len(protein_seq)} aa")
        print(f"  Sekwencja (pierwsze 40 aa): {protein_seq[:40]}")
        print(f"  Dodano rekord: {seq_id}_protein do pliku {filename}")
    else:
        print("  Brak kompletnych kodonów do translacji.")

    print("\n--- Wyszukiwanie ORF (Open Reading Frames) ---")
    min_orf = validate_positive_int("Podaj minimalną długość ORF (w nt, np. 30): ", 3, length)
    orfs = find_orfs(sequence, min_orf)

    if orfs:
        print(f"  Znaleziono {len(orfs)} ORF(ów) o długości >= {min_orf} nt:")
        for orf in orfs:
            print(f"    Rama {orf['frame']}: pozycja {orf['start']}-{orf['end']}, długość {orf['length']} nt")
    else:
        print(f"  Nie znaleziono ORF-ów o długości >= {min_orf} nt.")

    print(f"\nGotowe, Plik {filename} zawiera wszystkie rekordy FASTA.")


if __name__ == "__main__":
    main()
