import os
import subprocess
import numpy as np
import re
from ovito.io import import_file
from ovito.modifiers import ColorCodingModifier
from ovito.vis import Viewport


EJECUTABLE_C = "./fbmc"  
ARCHIVO_SIMULACION = "states/coords.xyz"
ARCHIVO_SUPERCELDA = "supercell/supercelda_temp.xyz"

RADIOS_A_SIMULAR = [round(x, 2) for x in np.arange(0.05, 0.95, 0.01)]

os.makedirs("states", exist_ok=True)
os.makedirs("supercell", exist_ok=True)
os.makedirs("renders_1-2", exist_ok=True)

def expand_lattice(input_file, output_file, rep_x=5, rep_y=5):
    """Expande la celda de la simulación."""
    with open(input_file, 'r') as f:
        lines = f.readlines()

    n_particles = int(lines[0].strip())
    header = lines[1].strip()
    match = re.search(r'Lattice="([^"]+)"', header)
    
    lattice_values = list(map(float, match.group(1).split()))
    v0, v1, v2 = np.array(lattice_values[0:3]), np.array(lattice_values[3:6]), np.array(lattice_values[6:9])

    particles = []
    for line in lines[2:2+n_particles]:
        parts = line.split()
        if len(parts) >= 4:
            particles.append((np.array([float(parts[0]), float(parts[1]), float(parts[2])]), float(parts[3])))

    new_particles = []
    for i in range(rep_x):
        for j in range(rep_y):
            shift = i * v0 + j * v1
            for pos, radius in particles:
                new_particles.append((pos + shift, radius))

    new_v0, new_v1, new_v2 = v0 * rep_x, v1 * rep_y, v2

    radios_unicos = sorted(list(set(r for pos, r in new_particles)))
    radio_grande = radios_unicos[-1]
    print(f"    -> Radio grande detectado: {radio_grande:.2f} (debería ser 1.0)")
    print(f"    -> Radio pequeño detectado: {radios_unicos[0]:.2f} (debería ser el ratio actual)")

    with open(output_file, 'w') as f:
        f.write(f"{len(new_particles)}\n")
        f.write(f'Lattice="{new_v0[0]} {new_v0[1]} {new_v0[2]} {new_v1[0]} {new_v1[1]} {new_v1[2]} {new_v2[0]} {new_v2[1]} {new_v2[2]}" '
                f'Properties=pos:R:3:Radius:R:1:Particle_Type:I:1\n')
        
        for pos, radius in new_particles:
            tipo = 1 if abs(radius - radio_grande) < 1e-5 else 2
            f.write(f"{pos[0]:.6f} {pos[1]:.6f} {pos[2]:.6f} {radius:.6f} {tipo}\n")

def render_ovito(input_xyz, output_png):
    """Usa el motor de OVITO para renderizar una imagen fotorrealista."""

    pipeline = import_file(input_xyz)
    
    color_mod = ColorCodingModifier(
        property="Particle_Type",
        start_value=1,
        end_value=2
    )
    pipeline.modifiers.append(color_mod)
    
    pipeline.add_to_scene()

    vp = Viewport(type=Viewport.Type.Ortho)
    vp.camera_dir = (0, 0, -1)
    vp.zoom_all(size=(1920, 1080))
    
    print(f"    -> Renderizando imagen: {output_png}...")
    vp.render_image(size=(1920, 1080), filename=output_png, background=(1.0, 1.0, 1.0))
    
    pipeline.remove_from_scene()

if __name__ == "__main__":
    print("Iniciando barrido de automatización...")
    
    for ratio in RADIOS_A_SIMULAR:
        print(f"\n--- Procesando radio pequeño = {ratio} ---")
        
        print("    -> Ejecutando simulación Montecarlo...")
        subprocess.run([EJECUTABLE_C, str(ratio)], check=True)
        
        print("    -> Expandiendo la red 5x5...")
        expand_lattice(ARCHIVO_SIMULACION, ARCHIVO_SUPERCELDA, rep_x=5, rep_y=5)
        
        archivo_foto = f"renders_1-2/fase_ratio_{ratio:.2f}.png"
        render_ovito(ARCHIVO_SUPERCELDA, archivo_foto)
        
    print("\n¡Barrido completado! Revisa la carpeta 'renders_1-2'.")