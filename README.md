# lab-pcb-fdtd-corners

PCB の 90° コーナーは本当に信号品質を悪くするのか — 自作の小さな 2D FDTD（Yee 格子 Maxwell ソルバ）で、直角配線・45° 面取り・R 曲げの 3 種類を比較した実験ノートです。

可視化はサーモグラフィー風（電界強度のヒートマップ）と、時間発展の GIF アニメーションで揃えています。スミスチャートのような専門記法は使いません。電子工学の予備知識が少ない方でも、絵で「ここで何が起きてるか」が伝わるところを狙いました。

## 何を確かめる

- 「90 度配線すると電子が飛び出す」は本当か（→ 結論: 物理的には誤り）
- 90° コーナーで信号は実際にどう振る舞うのか
- 45° 面取りや R 曲げと比べて、本当に大きな差があるのか
- 教科書（マイクロストリップ伝送線の特性インピーダンス公式）と、自作シミュの数値が合うか

## 動かす

Python 3.11+ と uv（または pip）があれば手元で動きます。実機・有償ツールは不要です。

```bash
git clone https://github.com/logicia32/lab-pcb-fdtd-corners
cd lab-pcb-fdtd-corners
uv sync     # または: pip install -e .

# 3 種類のコーナーを順に走らせて画像と GIF を出す
python scripts/run_corners.py
```

`outputs/` に以下が生成されます：

| ファイル | 中身 |
|---|---|
| `corner_90.png` | 90° コーナーの定常状態 電界強度マップ |
| `corner_45.png` | 45° 面取りの 〃 |
| `corner_round.png` | R 曲げの 〃 |
| `compare.png` | 3 種類を並べた比較図 |
| `corner_90.gif` | 90° の時間発展アニメ |
| `corner_45.gif` | 45° の 〃 |
| `corner_round.gif` | R 曲げの 〃 |

ベンチ目安: ノート PC（Intel Core i5 相当）で 3 種類合計 5〜10 分くらいです。

## 構造

```
src/
  fdtd.py            # 2D FDTD ソルバ本体（TM-z, Yee 格子, 簡易 PML）
  geometry.py        # 90° / 45° / R 曲げのトレース形状を作る
  source.py          # ガウシアン励振パルス
scripts/
  run_corners.py     # 3 種類を順に走らせて PNG と GIF を保存
tests/
  test_fdtd.py       # CFL・PEC・幾何の sanity チェック
```

テストは `pytest` で走ります（`pip install pytest` 後 `python -m pytest tests/`）。

## 正直に書いておく限界

このシミュレータと記事は、次の制約のもとで作っています。

- 2D シミュレーションです。3 D 効果（プレーン裏面からのリターン経路、層間の電磁結合）は完全には捕捉できません
- 実機検証はこのリポジトリには含まれません。シミュ主体です
- FDTD の精度は、格子サイズと PML 境界の質に依存します。教科書値との誤差は `theory_vs_sim.png` に出します
- 連作の第 1 本です。GND ガード・クロストーク・インピーダンス整合の話題は別リポで扱う予定

## 関連記事

Zenn に解説記事を書いています（公開後リンクを追記します）。
連作シリーズ `lab-pcb-physics` の第 1 本です。

## ライセンス

MIT License. © 2026 K. NISHIMURA
