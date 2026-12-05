# Issue #279: pytest の既定探索範囲

## 対象と判断

- Source Issue: https://github.com/Kenta-morimori/prj-flagella-estimation/issues/279
- 月次親: #277。workflow-only、execution:mac / mac_only、独立 condition 数 N/A、見積り5〜15分。
- default branch `main` の `8fd3c95ff0cdb26c3d9b39fe8f1411628c9e9ec4` を基点とする。
- Development 既存連携は空。`gh issue develop 279 --base main --name codex/issue279-pytest-testpaths --repo Kenta-morimori/prj-flagella-estimation` で作成し、`--list` で連携を確認。
- 共有checkoutのGit config書込みはsandboxにより拒否されたため、以後は `/private/tmp` の独立cloneで作業した。共有checkoutのbranch切替・編集はしていない。
- 正規testはすべて `tests/`。`.githooks/pre-commit` はrootからlight、`.github/workflows/ci.yml` はrootからfull pytestを起動する。
- `pyproject.toml` に `testpaths = ["tests"]` のみ追加。既定探索に適用し、明示targetの実行を保持する。marker・hook・CI・policy・dependencyは変更不要。

## 検証

sandboxのuv cacheアクセス制約を避けるため、以降の `uv run` には `UV_CACHE_DIR=/private/tmp/issue279-uv-cache` を使用した。pytestコマンドには `env -u PYTEST_ADDOPTS` を付け、除外用環境変数がないことを保証した。

| Command / check | 結果 |
| --- | --- |
| `uv sync --frozen` | PASS、既存lockfileの環境を構築 |
| `uv run pytest --collect-only -q -o testpaths=` | 修正前相当、1007 collected |
| `uv run pytest --collect-only -q` | 修正後、1007 collected |
| 上記出力の `::` を含むnode ID行の比較 | 1007件・順序とも完全一致、すべて `tests/` 配下 |
| 隔離fixture（以下） | 期待する失敗1件と成功3件をassert |
| `uv run pytest -q tests/test_git_hooks.py tests/test_codex_completion_reporting_policy.py tests/test_issue_execution_target.py tests/test_cs10_parallel_policy.py tests/test_issue_script_lifecycle.py tests/test_issue_roadmap_sync.py` | 23 passed in 0.66s |
| `uv run pytest -q -m light` | 375 passed, 632 deselected in 31.91s |
| `uv run ruff format --check .` | 237 files already formatted |
| `uv run ruff check .` | All checks passed |
| `uv run python tools/codex/check_issue_script_lifecycle.py --base HEAD` | PASS、exit 0 |
| `git diff --check` | PASS |

collection全文のdiffは末尾の所要時間のみ相違したため、node ID行に絞って比較した。#275の作業branchにある追加testは基点mainに含まれないため、Issue本文の640 deselectedと今回の632 deselectedは異なる。

### 隔離fixtureの再現方法

`tempfile.TemporaryDirectory` に現行 `pyproject.toml` をコピーし、次の3ファイルだけを作成した。既存outputsやartifactは読まず、変更・削除していない。

```python
# tests/test_regular.py
def test_regular():
    assert True

# outputs/investigation/test_broken.py
import issue279_missing_investigation_dependency

# outputs/investigation/test_explicit.py
def test_explicit():
    assert True
```

cloneの `.venv/bin/python -m pytest -q` をfixture rootからsubprocessで実行し、環境から `PYTEST_ADDOPTS` を除去して、以下をassertした。

1. コピーした設定から `testpaths` 行を除いた既存設定: root実行はexit 2、上記未導入moduleのImportErrorを再現。
2. 現行設定: root実行は1 passed、exit 0。
3. 現行設定で `tests` を明示: 1 passed、exit 0。
4. 現行設定で `outputs/investigation/test_explicit.py` を明示: 1 passed、exit 0。

一時fixtureはcontext manager終了で削除。調査専用scriptはPRへ追加せず、再現手順・結果をこの記録で保全する。

## Local reviewと制約

- diffはpytest設定1行とこのrun記録のみ。既定探索が正規testを欠落させないことと明示targetが動くことを確認した。
- full pytestは未実行。workflow-onlyのcollection設定変更であり、全node ID比較・targeted policy check・light suiteで検証し、simulationやrenderを伴う非light testの実行は省略した。
- 自動schema validationは未実行。workflow文書が将来用とする `.codex/schemas/review_result.schema.json` は存在しない。JSON parse、必須記録項目、enum値、PASS根拠をlocal reviewで照合した。
- user visual review不要。ADR不要（既存light/full方針を変えない限定設定）。Phase文書の変更不要。
- Cloud reviewはユーザー承認後のfinal candidate一度のみ。今回未依頼。required checks / codex-review-gateはPR上のmerge gateとして管理し、mergeしない。
- PR限定物の棚卸し: fixtureは削除、pytest設定は共通機能として保持、run記録は再現性証拠として保全。実装の残作業なし。
