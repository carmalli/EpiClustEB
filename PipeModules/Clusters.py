# Modulo para sacar los clusters de transmision

import os
from subprocess import run
import sys

def BuildCMD(args):
	from PipeModules.Repository import Programs
	clusters = Programs()["clusters"]
	python = Programs()["python3"]
	
	threshold = str(args.threshold)
	dist_file = args.dist_tab
	linkage = args.linkage
	old_tab = getattr(args, "old_tab", None)
	cmd = [python, clusters, dist_file, threshold, linkage]
	
	# El 4o argumento es opcional: solo se anyade si se ha indicado
	if old_tab:
		if not os.path.isfile(old_tab):
			sys.exit("ERROR: no existe el fichero de clusters antiguos: {}".format(old_tab))
		cmd.append(old_tab)

	return cmd
	
def RunClusters(args):
	cmd = BuildCMD(args)

	# Ejecutar el comando permitiendo salida directa por consola
	try:
		result = run(cmd, check=True)
	except CalledProcessError as e:
		print(f"[ERROR] Código de salida: {e.returncode}", file=sys.stderr)
		sys.exit(e.returncode)

	return result.returncode
