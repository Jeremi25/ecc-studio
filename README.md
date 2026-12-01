# ECC Studio

Aplikasi desktop (Tkinter) untuk belajar **ECC ElGamal** pada kurva eliptik, lengkap dengan **trace langkah demi langkah** (λ, x₃, y₃, double-and-add). Seluruh matematika ditulis sendiri dalam satu file: `standard_ecc.py`.

## Fitur

- Pembangkitan kunci publik, enkripsi, dan dekripsi ECC ElGamal
- Mode **Titik (x, y)** dan mode **Teks** (encoding Koblitz, UTF-8)
- Trace perhitungan yang bisa disalin atau disimpan ke `.txt`
- Tampilan angka Hex / Desimal
- Validasi parameter dan uji mandiri (secp256k1, NIST P-256)

## Cara kerja

Kurva `y² = x³ + ax + b (mod p)`, titik basis `G`, kunci privat `d`.

| Tahap | Rumus |
|---|---|
| Kunci publik | `Q = d·G` |
| Enkripsi | `C1 = k·G`, `C2 = M + k·Q` |
| Dekripsi | `M = C2 − d·C1` |

## Menjalankan

Butuh Python 3.8+ dan Tkinter (Linux: `sudo apt install python3-tk`). Tidak ada paket tambahan.

```bash
git clone https://github.com/Jeremi25/ecc-studio.git
cd ecc-studio
python standard_ecc.py
```

## Cara pakai

1. Pilih preset kurva (atau `Custom` dan isi `p`, `a`, `b`, `Gx`, `Gy`, `n`, `K`).
2. Isi kunci privat `d`, lalu klik **Hitung kunci publik Q = d · G**.
3. Pilih **Mode**, tulis data di kotak **Input**.
4. Klik **ENKRIPSI**. Hasil muncul di **Output**, jejak perhitungan di **Trace**.
5. Klik **⇅ Output → Input**, lalu **DEKRIPSI** untuk memeriksa hasilnya.

`k` boleh dikosongkan agar diacak otomatis.

### Contoh (preset bawaan, kurva `p = 17`)

`d = 7`, `k = 3`, input `10,6` → `Q = (0, 6)`, cipherteks `10,6,9,16`. Dekripsi mengembalikan `10,6`.

### Mode Teks

Butuh kurva besar (preset kecil tidak muat). Pilih `Custom` dan isi parameter secp256k1, atur Angka ke **Hex**, `K = 20`. Setiap byte menjadi satu baris cipherteks.

## Format cipherteks

Satu baris per blok: `C1x,C1y,C2x,C2y`. Basis angka (Hex/Desimal) saat dekripsi harus sama dengan saat enkripsi. Field kurva dan kunci paling aman ditulis dengan awalan `0x` untuk hex.

## Uji mandiri

Klik tombol **Uji mandiri**, atau:

```bash
python -c "import standard_ecc as e; e.self_test(print)"
```
