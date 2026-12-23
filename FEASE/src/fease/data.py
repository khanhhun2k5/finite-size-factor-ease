import hashlib
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from fease.common import PROCESSED, save_json

DEFAULT_RAW = r"C:\Users\khanh\OneDrive\Desktop\Project\EASE-HOSE\data\raw"
RAW = Path(os.environ.get("FEASE_RAW", DEFAULT_RAW))
REFERENCE = Path(os.environ.get("FEASE_REFERENCE", RAW.parent / "reference"))
FREEZE_DATE = pd.Timestamp("2026-11-25")
MAIN_START = pd.Timestamp("2018-06-01")
WIDE_START = pd.Timestamp("2022-01-04")
RAW_HASHES = {
    "extended_ohlcv_long.csv": "aab4ee3812ac589552c1e36d1658cba20f145a8b7558ff11f82fb54136c06dce",
    "hose_close_wide.csv": "3b3abc2738aa402be19fe48e108e4c9ae944eb437f709203ffc65dabdf8e91c4",
    "hose_ohlcv_long.csv": "1be4236e18b0cb870509481dd8132d1784b39a3d5c8bf72fea649a2eca90190e",
    "vnindex_ohlcv.csv": "fb440ef2156eba3d0521a4c7b2d6cfaf3ece2df991ad4510b34282a90555906a",
}


def panel_fingerprint():
    digest = hashlib.sha256(Path(__file__).read_bytes())
    for path in [RAW / name for name in RAW_HASHES] + [REFERENCE / "symbol_meta.csv", REFERENCE / "extended_universe.csv"]:
        digest.update(path.read_bytes())
    return digest.hexdigest()


def verify_raw():
    digests = {name: hashlib.sha256((RAW / name).read_bytes()).hexdigest() for name in RAW_HASHES}
    changed = [name for name, digest in digests.items() if digest != RAW_HASHES[name]]
    if changed:
        raise ValueError(f"Raw files differ from the frozen version: {changed}")
    return digests


def read_prices(name):
    frame = pd.read_csv(RAW / name, encoding="utf-8-sig", parse_dates=["time"])
    frame = frame[(frame["time"] <= FREEZE_DATE) & (frame["close"] > 0)]
    return frame.sort_values(["symbol", "time"]).reset_index(drop=True)


def read_metadata():
    return pd.read_csv(REFERENCE / "symbol_meta.csv", parse_dates=["listing_date"]).sort_values("sort_order")


def add_returns(prices, listing=None):
    prices = prices.copy()
    previous = prices.groupby("symbol")["close"].shift()
    previous_time = prices.groupby("symbol")["time"].shift()
    valid = previous.notna()
    if listing is not None:
        listed_from = prices["symbol"].map(listing)
        valid &= listed_from.isna() | (previous_time >= listed_from)
    prices["simple"] = (prices["close"] / previous - 1).where(valid)
    prices["log_return"] = np.log(prices["close"] / previous).where(valid)
    limit_up = (prices["simple"] >= 0.065) & (prices["close"] == prices["high"])
    limit_down = (prices["simple"] <= -0.065) & (prices["close"] == prices["low"])
    prices["near_limit"] = limit_up | limit_down
    return prices


def garch_filter(returns):
    from arch import arch_model

    residuals, parameters = {}, []
    for symbol in returns.columns:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            fit = arch_model(100 * returns[symbol], mean="Constant", vol="GARCH", p=1, q=1, dist="t").fit(disp="off")
        residuals[symbol] = fit.std_resid
        parameters.append({"symbol": symbol, "converged": fit.convergence_flag == 0, **fit.params.to_dict()})
    return pd.DataFrame(residuals), pd.DataFrame(parameters)


def select_wide_symbols(main_symbols, extended, calendar, count=40):
    candidates = extended[~extended["symbol"].isin(main_symbols)]
    window = candidates[candidates["time"].isin(calendar)]
    coverage = window.groupby("symbol")["time"].nunique() / len(calendar)
    liquid = candidates[candidates["time"].between("2022-01-01", "2023-12-31")]
    turnover = (liquid["close"] * liquid["volume"]).groupby(liquid["symbol"]).median()
    table = pd.DataFrame({"coverage": coverage, "turnover": turnover}).dropna()
    table = table.sort_values(["turnover"], ascending=False)
    chosen = table[table["coverage"] >= 0.99].head(count).index
    table["selected"] = table.index.isin(chosen)
    return list(chosen), table.rename_axis("symbol").reset_index()


def build_panels():
    digests = verify_raw()
    metadata = read_metadata()
    symbols = metadata["symbol"].tolist()
    listing = metadata.set_index("symbol")["listing_date"]
    main = add_returns(read_prices("hose_ohlcv_long.csv"), listing)
    window = main[main["time"] >= MAIN_START]
    returns = window.pivot(index="time", columns="symbol", values="log_return")[symbols]
    complete = returns.dropna()
    limits = window.pivot(index="time", columns="symbol", values="near_limit").reindex(complete.index)[symbols]
    innovations, parameters = garch_filter(complete)

    extended = add_returns(read_prices("extended_ohlcv_long.csv"))
    calendar = returns.index[returns.index >= WIDE_START]
    added, selection = select_wide_symbols(symbols, extended, calendar)
    joint = pd.concat([main, extended[extended["symbol"].isin(added)]])
    wide = joint[joint["time"].isin(calendar)].pivot(index="time", columns="symbol", values="log_return")
    wide = wide[symbols + added].dropna()
    wide_innovations, wide_parameters = garch_filter(wide)

    PROCESSED.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        PROCESSED / "panels.npz",
        fingerprint=np.array(panel_fingerprint()),
        returns=complete.to_numpy(),
        innovations=innovations.to_numpy(),
        near_limit=limits.to_numpy(dtype=bool),
        dates=complete.index.strftime("%Y-%m-%d").to_numpy(dtype="U10"),
        symbols=np.array(symbols, dtype="U8"),
        sectors=metadata["sector"].to_numpy(dtype="U32"),
        wide_innovations=wide_innovations.to_numpy(),
        wide_symbols=np.array(wide.columns, dtype="U8"),
        wide_dates=wide.index.strftime("%Y-%m-%d").to_numpy(dtype="U10"),
    )
    universe = pd.read_csv(REFERENCE / "extended_universe.csv")
    rejected = universe[~universe["eligible"].astype(bool)]
    late = rejected["reason"].str.startswith("dữ liệu bắt đầu sau")
    save_json(PROCESSED / "data_manifest.json", {
        "sha256": digests,
        "freeze_date": str(FREEZE_DATE.date()),
        "main_shape": complete.shape,
        "main_dates": [str(complete.index[0].date()), str(complete.index[-1].date())],
        "main_dates_dropped_incomplete": int(len(returns) - len(complete)),
        "main_garch_converged": int(parameters["converged"].sum()),
        "wide_shape": wide.shape,
        "wide_dates": [str(wide.index[0].date()), str(wide.index[-1].date())],
        "wide_garch_converged": int(wide_parameters["converged"].sum()),
        "wide_added_symbols": added,
        "candidates_rejected": len(rejected),
        "candidates_rejected_short_history": int(late.sum()),
        "candidates_rejected_other": rejected.loc[~late, ["symbol", "reason"]].to_dict("records"),
        "near_limit_share": float(limits.to_numpy(dtype=bool).mean()),
        "near_limit_days_share": float(limits.to_numpy(dtype=bool).any(axis=1).mean()),
        "delisted_history_available": False,
        "daily_exchange_history_available": False,
    })
    parameters.to_csv(PROCESSED / "garch_main.csv", index=False)
    selection.to_csv(PROCESSED / "wide_selection.csv", index=False)


def load_panels():
    path = PROCESSED / "panels.npz"
    if path.exists():
        with np.load(path) as archive:
            if "fingerprint" in archive.files and str(archive["fingerprint"]) == panel_fingerprint():
                return {name: archive[name] for name in archive.files}
    build_panels()
    with np.load(path) as archive:
        return {name: archive[name] for name in archive.files}


if __name__ == "__main__":
    build_panels()
