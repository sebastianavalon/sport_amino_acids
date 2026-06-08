# Purpose: Decode sample identifiers with Windows text encoding support.
# Usage: see README.md.

import os
import csv
import sys

def decode_code(code):
    cities = {"1": "Ostroda", "2": "Olsztyn", "3": "other"}
    types = {"1": "WPC", "2": "RPI", "3": "PPI", "4": "MIX"}
    times = {"0": "0", "1": "4", "2": "8"}
    
    parts = str(code).split('_')
    if len(parts) >= 4:
        city = cities.get(parts[0], "unknown")
        prod_type = types.get(parts[1], "unknown")
        participant = f"participant_{parts[2]}"
        time_val = times.get(parts[3], "unknown")
        return [city, prod_type, participant, time_val]
    else:
        return ["unknown", "unknown", "unknown", "unknown"]

def process_data():
    output_file = "wynik_rozszerzony.tsv"
    input_file = None

    if len(sys.argv) > 1:
        input_file = sys.argv[1]
    else:
        valid_extensions = ('.tsv', '.txt')
        files = [f for f in os.listdir('.') if f.endswith(valid_extensions) and f != output_file]
        
        if files:
            input_file = files[0]
            print(f"Przetwarzam plik: {input_file}")
        else:
            print("Błąd: Nie znaleziono plików .tsv lub .txt.")
            return

    processed_rows = []

    # ZMIANA: używamy encoding='cp1250', aby obsłużyć polskie znaki z Windowsa
    try:
        with open(input_file, 'r', encoding='cp1250', errors='replace') as f:
            reader = list(csv.reader(f, delimiter='\t'))
            
            if not reader:
                print("Plik jest pusty.")
                return

            header = reader[0]
            header.extend(['Lokalizacja', 'Typ_produktu', 'Uczestnik', 'Czas'])
            processed_rows.append(header)

            for row in reader[1:]:
                if not row or not row[0]: continue
                
                code = row[0]
                extra_columns = decode_code(code)
                processed_rows.append(row + extra_columns)

        # Zapisujemy wynik już w standardzie utf-8 (nowoczesny standard)
        with open(output_file, 'w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerows(processed_rows)
        
        print(f"Gotowe! Wynik w '{output_file}'.")

    except Exception as e:
        print(f"Błąd podczas przetwarzania: {e}")

if __name__ == "__main__":
    process_data()
