# VSM Docker Image

This project contains Python scripts by Elisa Trasatti and Massimo Viola to process In-SAR shapefiles and generate subsampled shapefile and scientific products. This process is meant to be executed inside a Docker container and working before executing the VSM procedure.

## 📦 Requirements

- [Docker](https://www.docker.com/) installed
- A `src/` directory containing the python code
- An input directory containing Sentinel-1 files for both ASC and DSC orbits:
  - `*.shp`
  - `*.dbf`
  - `*.shx`
  - `*.prj`

## 🛠️ Building the Docker Image

To build the Docker image, run:

```bash
docker build -t vsm-sub .
```

## ▶️ Running the Container

To run the `subsampling_init.py` script inside the Docker container:

```bash
docker run --rm \
  -v "$PWD/input:/data/in_files" \
  -v "$PWD/output:/data/out_files" \
  -e IN_DIR=/data/in_files \
  -e OUT_DIR=/data/out_files \
  -e DATE_START=20170101 \
  -e DATE_END=20190101 \
  vsm-sub
```

---

## ⚙️ Environment Variables

The following environment variables can be set to control the behavior of the subsampling process:

| Variable         | Description                                                                 | Example Value      | Default      |
|------------------|-----------------------------------------------------------------------------|--------------------|--------------|
| `IN_DIR`         | Input directory with shapefiles                                              | `/data/in_files`   | **Required** |
| `OUT_DIR`        | Output directory for results                                                 | `/data/out_files`  | **Required** |
| `DATE_START`     | Start date for time series selection (`YYYYMMDD` or `YYYY-MM-DD`)           | `20170101`         | **Required** |
| `DATE_END`       | End date for time series selection (`YYYYMMDD` or `YYYY-MM-DD`)             | `20180101`         | **Required** |
| `ORBIT`          | Orbit type (`ASC` or `DSC`)                                                 | `ASC`              | *Optional*   |
| `ILOS`           | Incidence angle (degrees)                                                   | `35.7`             | *Optional*   |
| `ALOS`           | Heading angle (degrees)                                                     | `10.2`             | *Optional*   |
| `VELOCITIES`     | Compute velocities (`True`/`False`)                                         | `True`             | `True`       |
| `UNIT_FACTOR`    | Unit for displacement (`mm`, `cm`, `m`, or numeric factor)                  | `mm` or `0.001`    | `0.001`      |
| `ZONE`           | UTM zone or custom zone identifier                                          | `Campi Flegrei`    | *Optional*   |
| `SENSOR`         | Sensor or mission name                                                      | `Sentinel-1`       | *Optional*   |
| `FILENAME`       | Base filename for output                                                    | `S1_ASC_2017...`   | *Optional*   |
| `VELOCITIES`     | Boolean for setting the generation of velocities output                     | `True`             | *Optional*   |

> **Note:**  
> - If `ILOS`, `ALOS`, `UNIT_FACTOR`, `ZONE`, or `SENSOR` are not set, they may be extracted automatically from the input metadata (e.g., XML files) if available.
> - `UNIT_FACTOR` can be a string (`mm`, `cm`, `m`, `km`) or a numeric value (e.g., `0.001`).

---

## 📤 Output Files

After running the process, the following outputs will be generated in the input directory:

- **Subsampled shapefile**:  
  A new shapefile with the suffix `_VSM.shp` containing the downsampled points and all required attributes for VSM processing.
- **Metadata JSON**:  
  A `.json` file with metadata describing the product, including:
  - Original and refined file names
  - Product format and feature type
  - Number of features
  - Coordinate system (e.g., `EPSG:4326`)
  - Bounding box
  - Zone, unit, measurement type, sensor, orbit direction, angles, date range, and description
  - List of variables/fields with units and descriptions
- **Log files**:  
  Text files with information about the subsampling process and any warnings or errors.
- **Other Products**:  
  Pngs which represent the outcome of each processes

---

## 📝 Notes

- The scripts in `src/` are designed to be modular and can be run individually for advanced workflows.
- The output coordinate system is typically `EPSG:4326` (WGS84, decimal degrees), unless otherwise specified.
- All environment variables can also be set in a `.env` file or passed directly to `docker run` as shown above.
- The output directory serves as a backup directory in which migrating original files for ASC and DSC and the shapefiles produced by the first subsampling procedure

---

## 📚 References

- For more details, see the code and comments in the `src/` directory.
- For scientific background, refer to the publications by Elisa Trasatti and Massimo Viola.

---

