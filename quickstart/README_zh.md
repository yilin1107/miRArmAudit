# miRArmAudit 0.6.0｜Windows 快速上手

適用於單端 small RNA-seq 的四行式 FASTQ 或 FASTQ.gz。先核對建庫方式、讀序方向及隨機側翼長度。分析依原讀序方向進行。雙端資料、拆分樣本索引、移除 UMI 重複讀序等步驟需要先行處理。

## 第一次使用

1. 完整解壓縮到可寫入的資料夾。保留同一層的 `armcheck` 與 `quickstart`。確認 Windows 已安裝 Python 3.11 以上，能使用 `py -3` 或 `python`。無需額外安裝套件。
2. 在 `quickstart` 內建立 `fastq` 資料夾，放入每份文庫的原始讀序。建議用代碼作檔名。
3. 複製 `samples_template.tsv` 並將副本命名為 `samples.tsv`。在標題下每份文庫填一列。檔案必須是 UTF-8 純文字，欄位以 Tab 分隔。請確認副檔名沒有多出 .txt。
4. 雙擊 `RUN_FASTQ.cmd`。程式會顯示進度與錯誤訊息，依執行時間建立 `results_YYYYMMDDhhmmss`，若同名則另加編號。正常完成後開啟結果資料夾的 `report.html`，先檢查 `qc.tsv`。若顯示失敗，請保留錯誤訊息並修正輸入，勿解讀不完整資料夾。

### 樣本表範例

下例有兩組、四份文庫，檔名為示意。把各列換成自己的資料。樣本名稱不重複，檔案路徑以 `fastq` 為起點。sample 與 group 建議使用英數字、底線或連字號，第一個字元限英數字或底線。

~~~tsv
sample	group	path
T1	tumor	T1.fastq.gz
N1	normal	N1.fastq.gz
T2	tumor	T2.fastq.gz
N2	normal	N2.fastq.gz
~~~

恰有兩組時，預設計算「先出現的組別減去第二組」的平均 log₂(5p/3p) 差，上例為 tumor 減 normal。單組或超過兩組均只執行文庫層級分析。雙擊模式不推定配對。若有配對設計，可另加 `donor` 欄並在命令列使用 `--paired` 檢查每位供者在兩組各有一份文庫。

## 哪些建庫需要額外設定

預設逐文庫檢查前 10,000 筆讀序，嘗試辨識 TGGAATTCTCGG 或 AGATCGGAAGAG。證據不足或混合時會停止。支援在樣本表增加 `adapter`、`trim5`、`trim3` 欄。自訂 adapter 必須是與讀序完全相符的 8 至 64 個 DNA 鹼基。遇到已知 4N_B 建庫，須自行指定兩端各去除四個鹼基。下例第二列僅適用於已確認有雙側四個隨機鹼基的設計。

~~~tsv
sample	group	path	adapter	trim5	trim3
S1	plasma	S1.fastq.gz	auto	0	0
S2	plasma	S2.fastq.gz	TGGAATTCTCGG	4	4
~~~

程式採第一個符合的接頭片段，保留去除接頭與側翼後長 17–30 個鹼基且只含 A/C/G/T 的讀序。預設不依品質值篩除。已移除接頭的 FASTQ 請改用主計數程式，避免再次切除。

## 參考資料與隱私

一般情況下程式會連線下載 miRBase 的兩份完整參考檔並檢查 SHA-256，建立人類 5p/3p 巢狀面板。網路較慢時可能需等待數分鐘。分析不會上傳讀序、樣本名稱或輸出。分析檔仍含樣本代碼、序列及計數，請留在經許可的環境。如有同步雲端的資料夾，先確認是否適合存放研究資料。

若要完全離線，以下兩種方式擇一，啟動時會自動偵測。

- 把與軟體固定雜湊相符的 miRBase 23.1 原檔放在 `quickstart/refs/mature.fa` 與 `quickstart/refs/hairpin.fa`。
- 把符合規格的自訂巢狀面板放在 `quickstart/panel.tsv`，欄位包含 rule、pair、arm、sequence。每條臂必須有一條精確序列且包含在 pool 中。雙擊模式支援以 exact、archive 或 miRBase 其中一個作參考規則名稱，另一個為 pool。

## 建議查看的結果

| 檔案 | 用途 |
|---|---|
| `qc.tsv` | 各文庫 adapter 探測結果、保留量及排除原因。若保留比例異常，先核對建庫資訊。 |
| `audit/report.html` | 共同覆蓋的配對、計數規則差異、逐一移除變異序列。 |
| `fast/summary.tsv`、`full/summary.tsv` | 各文庫每臂 Top 1 快篩與完整掃描結果。 |
| `ranges/ranges.tsv` | 兩組比較的上下限與造成端點的序列。範圍包含原始池化估計，描述計數選擇造成的變化，無法當作信賴區間。 |
| `ranges/trials.tsv` | 各序列的讀數排名、組間占比差、兩種短名單的選取結果、判定變化及離零程度。 |
| `ranges/summary.json` | 兩種短名單各自找到的事件、漏掉端點或最小離零距離的配對數，以及最大端點誤差。 |
| `run.json` | 成功執行的參數與摘要，便於日後複核。 |

有兩組時，流程會自動比較豐度 Top 2、占比差排序與完整掃描。每一臂各選取組間平均占比差最小及最大的序列。請在 `ranges/ranges.tsv` 比較 `top2_E` 與 `fraction_E`，數值為相對於完整掃描的兩端誤差較大值。`closest` 是完整掃描中最接近零的實際組間差，保留正負號。`closest_driver` 標示序列或原始池化值 `intact`。可在原始碼根目錄執行 `py -3.12 -B examples/shortlists.py toy` 試算四文庫人工範例。

預設兩條臂在兩種規則下都至少要有 10 條讀序。共同覆蓋為零時，請先查看逐文庫的 `full/eligibility.tsv`，避免把未達門檻解讀成無影響。其他參數與人工範例可參考[完整說明](../docs/raw.md)。
