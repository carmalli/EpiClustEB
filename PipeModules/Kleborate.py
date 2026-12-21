# Modulo para correr kleborate en todos los ensamblados de las K. pneumoniae de un directorio

from concurrent.futures import ProcessPoolExecutor, as_completed
import os
from subprocess import PIPE, run
import sys


def ProcessSample(sample, kleborate_bin):
    """Ejecuta Kleborate para una muestra y actualiza su historial"""
    from PipeModules.History import UpdateHistory

    assembly = f"{sample}.assembly.fasta"
    output = f"{sample}.kleborate_report.tsv"

    # Eliminar posibles índices temporales corruptos de BLAST dejados por ejecuciones anteriores
    for ext in [".nhr", ".nin", ".nsq", ".ndb", ".not", ".ntf", ".nto"]:
        tmp_blast_file = assembly + ext
        if os.path.exists(tmp_blast_file):
            try:
                os.remove(tmp_blast_file)
            except Exception:
                pass

    cmd = [kleborate_bin, "--assemblies", assembly, "-o", output, "--all"]

    result = run(cmd, stdout=PIPE, stderr=PIPE, text=True)

    if result.returncode == 0:
        print(f"\033[93mKleborate finalizado:\033[0m {sample}")
        UpdateHistory(cmd, "kleborate", sample)
        return (sample, True, None)
    else:
        return (sample, False, result.stderr)


def RunKleborate(args):
    """Identifica muestras Klebsiella y lanza Kleborate en paralelo"""
    from PipeModules.Repository import Programs

    programs = Programs()
    kleborate_bin = programs["kleborate"]

    # set para evitar duplicar muestras
    kp_samples = set()

    # 1. Buscar muestras identificadas como Klebsiella
    for f in os.listdir("."):
        # Filtramos ficheros de informe taxonómico (sylph) o de entrada
        if f.endswith(args.extension) or "sylph_report" in f:
            # Extraer el prefijo de la muestra limpando sufijos comunes
            sample = f.split(".")[0].split("_sylph")[0]
            assembly_path = f"{sample}.assembly.fasta"

            if not os.path.exists(assembly_path):
                continue

            # Verificar si se identificó Klebsiella
            try:
                with open(f, "r") as report_file:
                    for line in report_file:
                        if "Klebsiella" in line:
                            kp_samples.add(sample)
                            break
            except Exception:
                continue

    if not kp_samples:
        print("\033[93mNo se encontraron muestras de Klebsiella.\033[0m")
        return 0

    print(
        f"Muestras de Klebsiella detectadas para Kleborate: {len(kp_samples)}"
    )

    # Obtener hilos/procesos desde los argumentos
    max_workers = getattr(args, "threads", 4)

    # 2. Ejecución en paralelo
    errors = 0
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = [
            executor.submit(ProcessSample, sample, kleborate_bin)
            for sample in kp_samples
        ]

        for future in as_completed(futures):
            sample, success, stderr = future.result()
            if not success:
                print(f"\033[91mERROR en Kleborate para {sample}\033[0m")
                print("stderr:", stderr)
                errors += 1

    return 0 if errors == 0 else 1
