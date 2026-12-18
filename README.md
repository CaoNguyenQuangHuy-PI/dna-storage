# DNA Data Storage: encode / decode

Tool mã hóa tệp số thành oligo DNA để đặt tổng hợp, và giải mã reads sequencing ngược lại thành tệp gốc.
Scheme bám theo **Meiser et al., "Reading and writing digital data in DNA", Nature Protocols 15, 86–101 (2020)**
(code C++ tham chiếu của tác giả: https://github.com/reinhardh/dna_rs_coding).

## Dùng online

**https://caonguyenquanghuy-pi.github.io/dna-storage/**

Bản online chạy hoàn toàn trong trình duyệt (code Python trong `dnastore/` chạy qua [Pyodide](https://pyodide.org)),
nên mở được trên máy tính và điện thoại, không cần máy chủ, và tệp của người dùng không rời khỏi máy họ.
Lần mở đầu tiên tải khoảng 15 MB (Python + numpy), các lần sau trình duyệt dùng bản lưu sẵn.
Trang web: `index.html` + `worker.js` (gọi `dnastore/browser.py`), được GitHub Pages phục vụ từ nhánh `main`.

## Chạy website trên máy (kéo thả)

```bash
pip install -r requirements.txt
python -m dnastore web            # mở http://127.0.0.1:8000
```

Website có 3 tab: **Encode** (thả tệp, chọn dạng dữ liệu, độ dài oligo, mức ECC), **Mô phỏng sequencing**
(tạo reads FASTQ giả lập từ oligos.fasta) và **Decode** (thả reads + manifest.json để lấy lại tệp gốc).

## Dòng lệnh

```bash
python -m dnastore encode photo.jpg --type image --out enc
python -m dnastore simulate enc/oligos.fasta --out reads.fastq --coverage 30
python -m dnastore decode reads.fastq --manifest enc/manifest.json --out dec
```

## Output của encoder

| Tệp | Nội dung |
|---|---|
| `oligos.fasta` | Các oligo đầy đủ cần synthesis: `5'-0F + payload + revcomp(0R)-3'` |
| `oligos.csv` | Mỗi oligo: index, block, loại (data / outer_ecc), độ dài, GC, sequence |
| `manifest.json` | Số oligo, độ dài, primer, độ dài index, tham số ECC (n, k, N, K, nuss, số block, seed), GC, homopolymer. **Cần để decode.** |

## Scheme (Fig. 2 của paper)

1. Đóng gói tệp kèm header (magic, dạng dữ liệu, tên tệp, kích thước, SHA-256).
2. **Randomize**: XOR với chuỗi giả ngẫu nhiên (seed lưu trong manifest), giữ GC ≈ 50%, giảm homopolymer.
3. **Fragment**: chia thành k sequence mỗi block, mỗi sequence `nuss` symbol 14 bit (mặc định 12 → 168 bit).
4. **Outer code** Reed–Solomon trên GF(2^14) theo từng hàng symbol qua các sequence: thêm n−k sequence dư mỗi block
   (n ≤ 16.383; mặc định (n−k)/n = 30%). Sửa được tới n−k sequence bị mất mỗi block.
5. **Index** l = 4 symbol 6 bit (24 bit) cho mỗi sequence.
6. **Inner code** Reed–Solomon trên GF(2^6) trong mỗi sequence: K = nuss·14/6 + l, N = K + 2 (mặc định),
   ràng buộc K·mi = nuss·mo + l·mi.
7. Map 2 bit → 1 nt (00 A, 01 C, 10 G, 11 T), gắn primer 0F và reverse complement của 0R (+41 nt, Table 1).

Mặc định: payload 102 nt (N = 34), oligo 143 nt, ~1,15 bit/nt.

Decoder: tìm primer (cả hai chiều), cắt payload, giải inner code, chọn candidate xuất hiện nhiều nhất cho mỗi index,
giải outer code (erasure + error), bỏ XOR, kiểm tra SHA-256.

## Khác biệt so với code C++ gốc

- Viết lại bằng Python/numpy, cùng tham số và cấu trúc, **nhưng không tương thích từng bit** với output của
  `texttodna` (chuỗi giả ngẫu nhiên, đa thức nguyên thủy và vị trí header khác nhau). Decode tệp do tool này encode.
- Thêm header trong DNA (tên tệp, dạng dữ liệu, SHA-256) để khôi phục đúng định dạng và kiểm tra toàn vẹn.
- Index được XOR với một mask cố định để tránh chuỗi AAAA… ở các index nhỏ.

## Kiểm thử

```bash
PYTHONPATH=. python tests/test_rs.py
PYTHONPATH=. python tests/test_roundtrip.py
```
