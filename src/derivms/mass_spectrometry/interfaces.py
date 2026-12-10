from typing import Protocol, Iterable
from pathlib import Path
from pydantic import BaseModel


class Spectrum(BaseModel):
    rt_seconds: float
    ms_level: int
    mz: list[float]
    intensity: list[float]


class MassSpectrometryBackend(Protocol):
    def read_mzml(self, path: Path) -> Iterable[Spectrum]: ...
    def extract_xic(self, path: Path, mz: float, ppm: float) -> list[tuple[float, float]]: ...
    def match_precursor(self, observed_mz: float, theoretical_mz: float, ppm: float) -> bool: ...


class UnavailableBackend:
    def read_mzml(self, path: Path):
        raise NotImplementedError("PyOpenMS 不属于当前阶段依赖；未实现 mzML 读取。")
