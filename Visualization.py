import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
from matplotlib import cm
import glob
import re
import os

# ==========================================
# 1. SETTINGS
# ==========================================
GEOMETRY = "Flat"
#GEOMETRY = "Sphere"
#GEOMETRY = "Torus" 

folder = "output_openMP"
file_pattern = os.path.join(folder, "output_*.csv")
files = glob.glob(file_pattern)

if not files:
    print(f"Error: No CSV files found in '{folder}/'.")
    exit()

def extract_iteration(filename):
    match = re.search(r'output_(\d+)\.csv', filename)
    return int(match.group(1)) if match else -1

files.sort(key=extract_iteration)
N = np.loadtxt(files[0], delimiter=",").shape[0]

# ==========================================
# 2. GENERATE THE 3D MESH
# ==========================================
# ==========================================
# 2. GENERATE THE 3D MESH OR 2D GRID
# ==========================================
if GEOMETRY == "Flat":
    # For flat grid, create a simple 2D grid
    x_1d = np.linspace(0, 1, N)
    y_1d = np.linspace(0, 1, N)
    X, Y = np.meshgrid(x_1d, y_1d)
else:
    phi_1d = np.linspace(0, 2 * np.pi, N) 
    if GEOMETRY == "Sphere":
        theta_1d = np.linspace(0, np.pi, N) 
    else:
        theta_1d = np.linspace(0, 2 * np.pi, N) 

    Phi, Theta = np.meshgrid(phi_1d, theta_1d)

    if GEOMETRY == "Torus":
        R_major, r_minor = 40.0, 10.0
        X = (R_major + r_minor * np.cos(Theta)) * np.cos(Phi)
        Y = (R_major + r_minor * np.cos(Theta)) * np.sin(Phi)
        Z = r_minor * np.sin(Theta)
    elif GEOMETRY == "Sphere":
        R = 30.0
        X = R * np.sin(Theta) * np.cos(Phi)
        Y = R * np.sin(Theta) * np.sin(Phi)
        Z = R * np.cos(Theta)

    # --- NEW: STRIDING/DOWNSAMPLING ---
    step = max(1, N // 50) 
    X_mesh = X[::step, ::step]
    Y_mesh = Y[::step, ::step]
    Z_mesh = Z[::step, ::step]

# ==========================================
# 3. SET UP THE MATPLOTLIB FIGURE
# ==========================================
fig = plt.figure(figsize=(10, 8), facecolor='white')

if GEOMETRY == "Flat":
    # 2D heatmap for flat grid
    ax = fig.add_subplot(111)
    ax.set_facecolor('white')
else:
    # 3D plot for curved manifolds
    ax = fig.add_subplot(111, projection='3d')
    ax.set_facecolor('black')
    ax.set_axis_off()

title = ax.set_title(f"{GEOMETRY} - Iteration: 0", color='black' if GEOMETRY == "Flat" else 'white', fontsize=14)

# Color mapping (V concentration)
norm = plt.Normalize(vmin=0, vmax=0.4)
current_surface = [None]

# Create colorbar only once for Flat geometry
cbar = None
if GEOMETRY == "Flat":
    # Create a dummy image to set up the colorbar
    dummy_im = ax.imshow(np.zeros((N, N)), cmap='viridis', norm=norm, origin='lower', extent=[0, 1, 0, 1])
    cbar = plt.colorbar(dummy_im, ax=ax, label='V concentration')
    dummy_im.remove()  # Remove the dummy image

# ==========================================
# 4. THE ANIMATION LOOP
# ==========================================
# ==========================================
# 4. THE ANIMATION LOOP (Fixed for Matplotlib 3D)
# ==========================================
def update(frame_idx):
    filepath = files[frame_idx]
    data = np.loadtxt(filepath, delimiter=",")
    
    # Reshape data to 2D if it's 1D
    if data.ndim == 1:
        data = data.reshape((N, N))
    
    # 1. Completely wipe the axis clean
    ax.clear()
    
    # 2. Re-apply our aesthetic settings
    if GEOMETRY == "Flat":
        ax.set_facecolor('white')
        title_color = 'black'
    else:
        ax.set_facecolor('black')
        ax.set_axis_off()
        title_color = 'white'
    
    ax.set_title(f"{GEOMETRY} - Iteration: {extract_iteration(filepath)}", color=title_color, fontsize=14)
    
    # 3. Draw based on geometry type
    if GEOMETRY == "Flat":
        # 2D heatmap for flat grid
        im = ax.imshow(data, cmap='viridis', norm=norm, origin='lower', extent=[0, 1, 0, 1])
        ax.set_xlabel('X')
        ax.set_ylabel('Y')
        ax.set_aspect('equal')
        return [im]
    else:
        # 3D surface for curved manifolds
        surf = ax.plot_surface(
            X, Y, Z, 
            facecolors=cm.viridis(norm(data)),
            shade=False,
            rstride=1, cstride=1,
            edgecolor='gray',
            linewidth=0.1,
            alpha=0.9
        )
        
        # Rotate the camera
        ax.view_init(elev=30, azim=frame_idx * 0.5)
        
        # Draw coordinate reference lines
        if GEOMETRY == "Torus":
            R_major, r_minor = 40.0, 10.0
            theta_line = np.linspace(0, 2*np.pi, 100)
            
            # x = 0 lines
            for phi_val in [np.pi / 2, 3 * np.pi / 2]:
                x_line = (R_major + r_minor * np.cos(theta_line)) * np.cos(phi_val)
                y_line = (R_major + r_minor * np.cos(theta_line)) * np.sin(phi_val)
                z_line = r_minor * np.sin(theta_line)
                ax.plot(x_line, y_line, z_line, 'b-', linewidth=2)
            
            # y = 0 lines
            for phi_val in [0, np.pi]:
                x_line = (R_major + r_minor * np.cos(theta_line)) * np.cos(phi_val)
                y_line = (R_major + r_minor * np.cos(theta_line)) * np.sin(phi_val)
                z_line = r_minor * np.sin(theta_line)
                ax.plot(x_line, y_line, z_line, 'b-', linewidth=2)
        
        elif GEOMETRY == "Sphere":
            R = 30.0
            theta_line = np.linspace(0, np.pi, 100)
            
            # x = 0 lines
            for phi_val in [np.pi / 2, 3 * np.pi / 2]:
                x_line = R * np.sin(theta_line) * np.cos(phi_val)
                y_line = R * np.sin(theta_line) * np.sin(phi_val)
                z_line = R * np.cos(theta_line)
                ax.plot(x_line, y_line, z_line, 'r-', linewidth=2)
            
            # y = 0 lines
            for phi_val in [0, np.pi]:
                x_line = R * np.sin(theta_line) * np.cos(phi_val)
                y_line = R * np.sin(theta_line) * np.sin(phi_val)
                z_line = R * np.cos(theta_line)
                ax.plot(x_line, y_line, z_line, 'r-', linewidth=2)
        
        return [surf]

# ==========================================
# 5. RENDER & DISPLAY
# ==========================================
print(f"Rendering {len(files)} frames for {GEOMETRY}...")
ani = animation.FuncAnimation(fig, update, frames=len(files), interval=100, blit=False)

# 1. Force the exact save path to be right next to this Python script
script_dir = os.path.dirname(os.path.abspath(__file__))
output_filename = os.path.join(script_dir, f"gray_scott_mesh_{GEOMETRY.lower()}.gif")

print(f"Saving GIF directly to: {output_filename}")

# 2. Save the GIF FIRST
try:
    ani.save(output_filename, writer='pillow', fps=15)
    print("GIF successfully saved!")
except Exception as e:
    print(f"Error saving GIF! Do you have Pillow installed? Error: {e}")

# 3. Open the interactive window AFTER the save is complete
print("Opening interactive window. Close the window to end the script.")
plt.show()