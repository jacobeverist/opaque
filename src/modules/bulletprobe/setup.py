from distutils.core import setup
from distutils.extension import Extension
import distutils.sysconfig
import os
from Cython.Build import cythonize

if os.name == 'posix':

	# Bullet 3.x from Homebrew (macOS) or the system package (Linux)
	PREFIX = '/opt/homebrew' if os.path.isdir('/opt/homebrew/include/bullet') else '/usr/local'
	if not os.path.isdir(PREFIX + '/include/bullet'):
		PREFIX = '/usr'
	BULLET_DIR = PREFIX + '/include/bullet'

	ext_modules = [Extension("bulletsnakeprobe",
			["bulletsnakeprobe.pyx", "BulletSnake.cpp"],
			language="c++",
			include_dirs=[BULLET_DIR],
			library_dirs=[PREFIX + '/lib'],
			libraries=["BulletDynamics", "BulletCollision", "LinearMath"],
								)]

elif os.name == 'nt':

	BULLET_DIR = '.\\bullet-2.81'

	ext_modules = [Extension("bulletsnakeprobe",
			["bulletsnakeprobe.pyx", "BulletSnake.cpp"],
			language="c++",
			include_dirs=[BULLET_DIR + '\\src'],
			#libraries=["BulletDynamics_Debug", "LinearMath_Debug", "BulletCollision_Debug"],
			libraries=["BulletDynamics", "linearmath", "BulletCollision"],
			#libraries=["BulletDynamics_vs2008_debug", "LinearMath_vs2008_debug", "BulletCollision_vs2008_debug"],
			#libraries=["BulletDynamics_vs2008", "LinearMath_vs2008", "BulletCollision_vs2008"],
			#library_dirs=[BULLET_DIR + '\\lib'],
			#library_dirs=[BULLET_DIR + '\\lib\\Release'],
			library_dirs=[BULLET_DIR + '\\lib\\Debug'],
								)]

setup(
  name = 'Bullet Snake Probe',
  ext_modules = cythonize(ext_modules, compiler_directives={'language_level': "3"})
)

