from distutils.core import setup
from distutils.extension import Extension
from Cython.Build import cythonize

ext_modules = [Extension("icp", ["icp.pyx"])]

setup(
  name = 'Joint Transformations',
  ext_modules = cythonize(ext_modules, compiler_directives={'language_level': "3"})
)

