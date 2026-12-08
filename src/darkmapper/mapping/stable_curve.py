import random

from darkmapper.perception.curves import StableCurve


class GlobalRandomStableCurve(StableCurve):
    """``perception.curves.StableCurve`` with the legacy mapping version's effect on the global
    ``random`` module: it seeded it with 0 and drew the 2 * len(posture) jitters from it, so
    the draws after a construction (hull jitter, particle initialization and resampling) start
    from that state. The curve itself uses its own generator."""

    def __init__(self, posture):
        random.seed(0)
        super().__init__(posture)
        for _ in range(2 * len(posture)):
            random.gauss(0.0, 0.0001)

    def getPoses(self):
        return self.poses()
