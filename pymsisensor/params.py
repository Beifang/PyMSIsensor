from __future__ import annotations

from dataclasses import dataclass


@dataclass
class Param:
    # Values copied from cpp `param.h` defaults (`Param::Param()`).
    MininalHomoSize: int = 5
    ContextLength: int = 5
    MaxHomoSize: int = 50
    MaxMicrosate: int = 5  # used by scan (max microsatellite repeat unit length)
    Repeats: int = 3  # minimal repeat times for calling a microsatellite site

    MinMicrosate: int = 3  # minimal microsatellite repeat times for counting (in read genotyping)
    MinMicrosateForDis: int = 5
    MaxMicrosateForDis: int = 40
    MininalHomoForDis: int = 10

    # filtering
    HomoOnly: int = 0
    MicrosateOnly: int = 0

    # distribution / genotyping
    s_dispots: int = 100
    covCutoff: int = 20
    fdrThreshold: float = 0.05
    comentropyThreshold: float = 0.3
    Normalization: int = 0

    # windows
    windowSize: int = 500000
    numberThreads: int = 1

    # constants from cpp `param.h`
    MAX_READ_LENGTH: int = 110
    MAX_SPAN_SIZE: int = 1000

