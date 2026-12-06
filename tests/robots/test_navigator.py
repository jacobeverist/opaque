"""Navigator state machine: every state has its handler method."""

from darkmapper.robots.snake.navigator import NavState, PathState
from darkmapper.robots.snake.navigator import TestNavigation as Navigator


def test_every_state_has_a_handler():
    for state in NavState:
        assert callable(getattr(Navigator, "_global_" + state.name.lower()))
    for state in PathState:
        assert callable(getattr(Navigator, "_path_" + state.name.lower()))
