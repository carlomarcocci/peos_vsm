# VSM Docker Image

This project contains a Python script to process shapefiles and generate shapefile, csv and geojson outputs using the VSM process (Volcanic and Seismic source Modelling) by Elisa Trasatti. This process is meant to be executed inside a Docker container and working alongside a subsampling procedure.

## 📦 Requirements

- [Docker](https://www.docker.com/) installed
- A `VSM/` directory containing the python code and assets
- An input directory containing a `VSM_input.txt` file and files for both ASC and DSC orbits:
  - `*.shp`
  - `*.dbf`
  - `*.shx`
  - `*.prj`
If a `VSM_input.txt` is not manually prepared the system will take a default configuration.

## 🛠️ Building the Docker Image

To build the Docker image, run:

```bash
docker build -t vsm-app .
```

## ▶️ Running the Container

To run the `VSM_init.py` script inside the Docker container:

```bash
docker run --rm \
  -v "$PWD/input:/data/in_files" \
  -v "$PWD/output:/data/out_files" \
  -e IN_DIR=/data/in_files \
  -e OUT_DIR=/data/out_files \
  vsm-app
```

## ⚙️ Automated Process

When the container starts:
- The script [`VSM_init.py`](VSM_mogi/VSM/VSM_init.py) searches the input folder for two shapefiles named according to the pattern `<orbit>_<orbitType>_<dtStart>_<dtEnd>_sub_VSM.shp` (one ASC and one DSC).
- If `VSM_input.txt` is not found, it is created by copying the template and replacing the first two lines with the correct paths.
- The VSM procedure is executed (`VSM.read_VSM_settings` and `VSM.iVSM`).
- All output files and the used input file are moved to a subfolder in the output directory, organized by orbit and time interval.

## 📄 VSM_input.txt Structure

The `VSM_input.txt` file is the main configuration file for the VSM process.  
If not provided, it will be generated automatically with default values.

Below is a commented example of a typical `VSM_input.txt`:

```
../work/test/test_geo #### output folder
../work/data/2017/S1_ASC_20161214_20171227_sub_VSM.shp ../work/data/2017/S1_DSC_20161219_20171226_sub_VSM.shp
None #### GNSS dataset with full path
None #### leveling dataset with full path
None #### EDM dataset with full path
None #### tilt dataset with full path
None #### strain dataset with full path
1.0 #### weight of the InSAR dataset(s). Default is 1 if present, 0 if not
0.0 #### weight of the GNSS dataset. Default is 1 if present, 0 if not
0.0 #### weight of the leveling dataset(s). Default is 1 if present, 0 if not
0.0 #### weight of the EDM dataset(s). Default is 1 if present, 0 if not
0.0 #### weight of the tilt dataset(s). Default is 1 if present, 0 if not
0.0 #### weight of the strain dataset(s). Default is 1 if present, 0 if not
50000000000.0 #### shear modulus (Pa)
0.25 #### Poisson coefficient
1  #### number of sources (up to 10)
0 #### id of the source (0:Mogi, 1:McTigue, 2:sill, 3:spheroid; 4:moment tensor; 5:rectangular dislocation)
422000	432000 #### min and max of the East position of the source center (m, UTM projection)
4515000	4525000 #### min and max of the North position of the source center (m, UTM projection)
2000	5000 #### min and max of the depth of the source center (m, positive downward)
1000000.0	20000000.0  #### min and max of the volume variation (or volume variation rate) (m3 or m3/yr)
1 #### inversion tool (0:Neighbourhood Algorithm, 1:Bayesian Inference)
10 20 #### 0:first parameter:number of samples, second parameter:number of resamples, 1:first parameter:number of random walks, second parameter:width of bins
5000 #### 0:number of iterations, 1:number of steps in each random walk
1000 #### number of burn-in models for the plots
```

**Notes:**
- Each line corresponds to a specific parameter or dataset.  
- If a dataset is not used, write `None`.
- The number of sources and their parameters are specified after the elastic parameters.
- For each source, specify its type (id) and parameter ranges as shown.

---

## 🔎 Source Selection and Output

You can define multiple sources in the input file. For each source, specify its type (by id) and parameter ranges.  
The output for each source will include a GeoJSON file, and for some types, a 3D GeoJSON representation.

| Id | Source                  | Info                                                                                                   | Filename Geo-JSON         | 3D Geo-JSON Output |
|----|-------------------------|--------------------------------------------------------------------------------------------------------|---------------------------|--------------------|
| 0  | Sphere Point Source     | "Mogi" source, simplest model considering a single point of dilatation/contraction                     | source_sphere_ps*         | Sphere with radius estimated as depth/4 |
| 1  | Sphere Finite Volume    | Sphere McTigue - spherical cavity with a specified radius. Similar to the previous one only for depth>>radius | source_sphere_fv*         | Sphere with given radius |
| 2  | Penny-shaped Crack      | "Sill" source, flat disk with negligible thickness undergoing internal over/under pressure             | source_penny_sc*          | Represented as a thin lens with vertical axis estimated as Radius/1000 or from the volume variation |
| 3  | Spheroid               | Prolate spheroid model: ellipsoid with semi-axes a, b, c with b=c and b<a. The ratio b/a is a result.  | source_spheroid*          | Spheroid with axes a, a*ratio, a*ratio. Dip and strike angles orient the spheroid in 3D space |
| 4  | Moment Tensor           | More general point-source - includes 3 orthogonal dipoles and 3 double couples. Not included in this VSM version | source_moment_tensor*     | No                 |
| 5  | Rectangular Dislocation | Okada source - if only tensile dislocation is allowed, it represents a sill-like source or a magma dike; if shear is allowed, it represents a seismic source | source_dislocation**      | No                 |

\* "Point" type  
\** "Polygon" type  

---

**Tip:**  
- You can specify up to 10 sources in the input file.
- Each source will generate its own output files, named according to the type and order.
- To operate the creation of PEOS file is setted to default *true* a boelean variable 'PEOS', set to false to disable

For more details, see the template in `VSM/assets/VSM_input_default.txt` or the code documentation.