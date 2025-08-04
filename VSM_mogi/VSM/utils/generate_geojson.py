import numpy as np
from scipy.spatial import Delaunay
import json
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import pydeck as pdk
import pandas as pd
import os
from pyproj import Transformer

def utm33_to_latlon(x, y):
    """
    Convert UTM zone 33N (EPSG:32633) to latitude and longitude (EPSG:4326).
    """
    transformer = Transformer.from_crs("epsg:32633", "epsg:4326", always_xy=True)
    lon, lat = transformer.transform(x, y)
    return lat, lon

def latlon_to_utm33(lat, lon):
    """
    Convert latitude and longitude (EPSG:4326) to UTM zone 33N (EPSG:32633).
    """
    transformer = Transformer.from_crs("epsg:4326", "epsg:32633", always_xy=True)
    x, y = transformer.transform(lon, lat)
    return x, y

def convert_points_utm33_to_latlon(points):
    """
    Convert an array of points from UTM33 to lat/lon.
    """
    transformer = Transformer.from_crs("epsg:32633", "epsg:4326", always_xy=True)
    lon, lat = transformer.transform(points[:, 0], points[:, 1])
    return np.column_stack((lon, lat, points[:, 2]))

def rotate_points(points, strike_deg, dip_deg):
    """
    Rotate 3D points according to strike (Z axis) and dip (X' axis), both in degrees.
    Strike: rotation around Z (vertical axis)
    Dip: rotation around X' (rotated axis)
    """
    strike = np.deg2rad(strike_deg)
    dip = np.deg2rad(dip_deg)
    # Rotation around Z (strike)
    Rz = np.array([
        [np.cos(strike), -np.sin(strike), 0],
        [np.sin(strike),  np.cos(strike), 0],
        [0, 0, 1]
    ])
    # Rotation around X (dip)
    Rx = np.array([
        [1, 0, 0],
        [0, np.cos(dip), -np.sin(dip)],
        [0, np.sin(dip),  np.cos(dip)]
    ])
    # Apply strike first, then dip
    return points @ Rz.T @ Rx.T

def generate_ellipsoid_cubed_sphere(a, b, c, resolution=10, center=(0, 0, 0)):
    """
    Generate an ellipsoid using the cubed sphere approach (with triangular mesh).
    
    Parameters:
        a, b, c: radii along x, y, z axes
        resolution: number of subdivisions per cube face
        center: center of the ellipsoid
    
    Returns:
        points_3d: array of 3D coordinates
        triangles: list of triangular faces
    """
    # Generate the cube faces in parameter space
    face_dirs = [
        (1, 0, 0), (-1, 0, 0),
        (0, 1, 0), (0, -1, 0),
        (0, 0, 1), (0, 0, -1)
    ]
    
    vertices = []
    triangles = []
    index_offset = 0

    for face in face_dirs:
        fx, fy, fz = face
        for i in range(resolution + 1):
            for j in range(resolution + 1):
                u = -1.0 + 2.0 * i / resolution
                v = -1.0 + 2.0 * j / resolution
                if fx != 0:
                    x = fx
                    y = u
                    z = v
                elif fy != 0:
                    x = u
                    y = fy
                    z = v
                else:
                    x = u
                    y = v
                    z = fz
                
                # Normalize to sphere
                norm = np.linalg.norm([x, y, z])
                x, y, z = x / norm, y / norm, z / norm

                # Scale to ellipsoid
                x = a * x + center[0]
                y = b * y + center[1]
                z = c * z + center[2]

                vertices.append([x, y, z])

        # Connect triangles per face
        for i in range(resolution):
            for j in range(resolution):
                idx = lambda ii, jj: index_offset + ii * (resolution + 1) + jj
                v0 = idx(i, j)
                v1 = idx(i + 1, j)
                v2 = idx(i + 1, j + 1)
                v3 = idx(i, j + 1)
                triangles.append([v0, v1, v2])
                triangles.append([v0, v2, v3])

        index_offset += (resolution + 1)**2

    return np.array(vertices), np.array(triangles)

def generate_ellipsoid(a, b, c, n_u=30, n_v=15, center=(0, 0, 0)):
    """
    Generate a 3D ellipsoid (or sphere if a = b = c) centered at a given point.
    
    Parameters:
        a, b, c: radii along x, y, z axes
        n_u, n_v: resolution of the grid
        center: tuple (x0, y0, z0) for ellipsoid center
    
    Returns:
        points_3d: array of 3D coordinates
        triangles: indices of Delaunay triangles
    """
    u = np.linspace(0, 2 * np.pi, n_u)
    v = np.linspace(0, np.pi, n_v)
    u, v = np.meshgrid(u, v)
    u = u.flatten()
    v = v.flatten()

    x = a * np.cos(u) * np.sin(v) + center[0]
    y = b * np.sin(u) * np.sin(v) + center[1]
    z = c * np.cos(v) + center[2]

    points_3d = np.vstack([x, y, z]).T
    points_2d = np.vstack([u, v]).T
    tri = Delaunay(points_2d)

    return points_3d, tri.simplices

def export_geojson_3d_latlon(points, triangles, filename="ellipsoid_3d_latlon.geojson"):
    """
    Export triangles as a single MultiPolygon in GeoJSON using lat/lon (EPSG:4326).
    """
    transformer = Transformer.from_crs("epsg:32633", "epsg:4326", always_xy=True)
    polygons = []
    for tri in triangles:
        coords_xyz = [points[i] for i in tri] + [points[tri[0]]]
        coords_latlon = []
        for x, y, z in coords_xyz:
            lon, lat = transformer.transform(x, y)
            coords_latlon.append([lon, lat, z])
        polygons.append([coords_latlon])

    geojson = {
        "type": "FeatureCollection",
        "crs": {
            "type": "name",
            "properties":{
            "name": "urn:ogc:def:crs:epsg:4326"
            }
        },
        "features": [
            {
                "type": "Feature",
                "geometry": {
                    "type": "MultiPolygon",
                    "coordinates": polygons
                },
                "properties": {
                    "crs": "EPSG:4326"
                }
            }
        ]
    }

    with open(filename, "w") as f:
        json.dump(geojson, f, indent=2)
    print(f"Lat/lon GeoJSON saved to {filename}")

def visualize_with_pydeck(points, triangles, filename="ellipsoid_pydeck.html"):
    """
    Visualize 3D triangles using Pydeck as extruded polygons.
    
    Parameters:
        points: Nx3 array of vertices
        triangles: Mx3 array of triangle indices
        filename: output HTML file
    """
    features = []
    for tri in triangles:
        coords = [points[i].tolist() for i in tri] + [points[tri[0]].tolist()]
        features.append({
            "polygon": coords
        })

    df = pd.DataFrame(features)

    layer = pdk.Layer(
        "PolygonLayer",
        df,
        get_polygon="polygon",
        get_fill_color="[200, 30, 0, 80]",
        get_line_color=[0, 0, 0],
        get_line_width=1,
        extruded=True,
        wireframe=True,
        pickable=False,
    )

    view_state = pdk.ViewState(
        longitude=points[:, 0].mean(),
        latitude=points[:, 1].mean(),
        zoom=10,
        pitch=45,
        bearing=0,
    )

    r = pdk.Deck(
        layers=[layer],
        initial_view_state=view_state,
        tooltip={"text": "3D Triangle"},
    )

    r.to_html(filename, notebook_display=False)
    print(f"3D visualization saved to {filename}")

def plot_ellipsoid(points, triangles):
    """
    Plot the 3D ellipsoid mesh using matplotlib.
    """
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    for tri in triangles:
        tri_pts = points[tri]
        tri_pts = np.vstack([tri_pts, tri_pts[0]])
        ax.plot(tri_pts[:, 0], tri_pts[:, 1], tri_pts[:, 2], 'b-')

    ax.scatter(points[:, 0], points[:, 1], points[:, 2], c='r', s=10)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_zlabel("Z")
    ax.set_title("3D Rotational Ellipsoid")
    plt.show()

if __name__ == "__main__":
    # Sphere centered at UTM33 coordinates (426200, 4518800, -4000)
    radius = 1000
    center = (426200, 4518800, -4000)
    output_dir = os.path.dirname(__file__)

    #points_3d, triangles = generate_ellipsoid(radius, radius, radius, n_u=50, n_v=25, center=center)
    points_3d, triangles = generate_ellipsoid_cubed_sphere(radius, radius, 10 , resolution=10, center=center)    

    geojson_file = os.path.join(output_dir, "ellipsoid_3d.geojson")
    html_file = os.path.join(output_dir, "ellipsoid_pydeck.html")

    export_geojson_3d_latlon(points_3d, triangles, geojson_file)
    plot_ellipsoid(points_3d, triangles)
    points_geo = convert_points_utm33_to_latlon(points_3d)
    visualize_with_pydeck(points_geo, triangles, filename=html_file)
