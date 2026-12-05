import darkmapper


def test_version() -> None:
    assert darkmapper.__version__ == "0.1.0"


def test_classes_stay_classes() -> None:
    """A decorator left on a class by a move (as @logFunction on MapState) replaces it with a
    function, and pickling its instances fails (map_*.obj with --plots)."""
    import ast
    import importlib
    import inspect
    import pkgutil

    for info in pkgutil.walk_packages(darkmapper.__path__, "darkmapper."):
        module = importlib.import_module(info.name)
        tree = ast.parse(inspect.getsource(module))
        for node in tree.body:
            if isinstance(node, ast.ClassDef):
                assert inspect.isclass(getattr(module, node.name)), f"{info.name}.{node.name}"
