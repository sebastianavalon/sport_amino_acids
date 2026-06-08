# Purpose: Remove or inspect unique records in source tables.
# Usage: see README.md.

import os
import csv
import sys

def load_data(filepath):
    """Wczytuje plik tsv/txt i zwraca nagłówek oraz słownik {kod: pełny_wiersz}."""
    data = {}
    header = None
    # Próbujemy cp1250 (Windows), jeśli zawiedzie, używamy utf-8
    try:
        with open(filepath, 'r', encoding='cp1250') as f:
            reader = list(csv.reader(f, delimiter='\t'))
    except UnicodeDecodeError:
        with open(filepath, 'r', encoding='utf-8') as f:
            reader = list(csv.reader(f, delimiter='\t'))

    if reader:
        header = reader[0]
        for row in reader[1:]:
            if row:
                # Kluczem jest pierwsza kolumna (name)
                data[row[0]] = row
    return header, data

def sync_files():
    file1 = None
    file2 = None

    # 1. Wykrywanie plików
    if len(sys.argv) > 2:
        file1 = sys.argv[1]
        file2 = sys.argv[2]
    else:
        extensions = ('.txt', '.tsv')
        all_files = [f for f in os.listdir('.') if f.endswith(extensions) and "_synced" not in f]
        if len(all_files) == 2:
            file1, file2 = all_files
        else:
            print("Błąd: Musisz podać 2 pliki jako flagi lub mieć dokładnie 2 pliki txt/tsv w folderze.")
            return

    # 2. Wczytywanie danych
    h1, d1 = load_data(file1)
    h2, d2 = load_data(file2)

    if not d1 or not d2:
        print("Błąd: Jeden z plików jest pusty.")
        return

    # Zbiory kodów
    codes1 = set(d1.keys())
    codes2 = set(d2.keys())

    # 3. Wyliczanie różnic (co zostanie usunięte)
    only_in_f1 = sorted(list(codes1 - codes2))
    only_in_f2 = sorted(list(codes2 - codes1))
    common_codes = sorted(list(codes1 & codes2))

    # --- RAPORT W TERMINALU ---
    print(f"\n{'='*50}")
    print(f"RAPORT SYNCHRONIZACJI")
    print(f"{'='*50}")
    print(f"Plik 1: {file1} ({len(codes1)} próbek)")
    print(f"Plik 2: {file2} ({len(codes2)} próbek)")
    print(f"Wspólne próbki: {len(common_codes)}")
    print(f"{'='*50}")

    if only_in_f1:
        print(f"\n[-] Usunięte z {file1} (brak odpowiednika w drugim pliku):")
        for code in only_in_f1:
            print(f"    - {code}")
    else:
        print(f"\n[+] Wszystkie kody z {file1} znalazły swoje pary.")

    if only_in_f2:
        print(f"\n[-] Usunięte z {file2} (brak odpowiednika w pierwszym pliku):")
        for code in only_in_f2:
            print(f"    - {code}")
    else:
        print(f"\n[+] Wszystkie kody z {file2} znalazły swoje pary.")
    print(f"{'='*50}\n")

    # 4. Zapisywanie zsynchronizowanych plików
    out1 = os.path.splitext(file1)[0] + "_synced.tsv"
    out2 = os.path.splitext(file2)[0] + "_synced.tsv"

    for outfile, header, data_dict in [(out1, h1, d1), (out2, h2, d2)]:
        with open(outfile, 'w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerow(header)
            for code in common_codes:
                writer.writerow(data_dict[code])

    print(f"Sukces: Zapisano {out1} oraz {out2}")

if __name__ == "__main__":
    sync_files()
