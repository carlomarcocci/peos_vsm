import os
import re

def find_source_component(folder_out):
    """
    Searches for geojson files in the given output folder that start with 'source' and end with '_3D.geojson'.
    Returns a tuple: (component, number_of_sources)
    - component: If multiple files are found, returns the component between 'source1_' and '_3D' from the file starting with 'source1'.
                 If only one file is found, returns the component between 'source_' and '_3D'.
                 If no matching files are found, returns None.
    - number_of_sources: The number of matching geojson files found.

    Parameters
    ----------
    folder_out : str
        Path to the output folder where the geojson files are located.

    Returns
    -------
    tuple (str or None, int)
        The extracted component from the filename as described above, and the number of matching files.

    Example
    -------
    # If folder_out contains:
    #   source1_example_3D.geojson
    #   source2_other_3D.geojson
    # find_source_component(folder_out) -> ('example', 2)
    """
    files = [f for f in os.listdir(folder_out)
             if f.startswith('source') and f.endswith('_3D.geojson')]
    n_sources = len(files)
    if not files:
        return None, 0

    if n_sources > 1:
        files_1 = [f for f in files if f.startswith('source1')]
        if files_1:
            target_file = files_1[0]
            number = '1'
        else:
            target_file = files[0]
            number = ''
    else:
        target_file = files[0]
        number = ''

    pattern = rf"^source{number}_(.+?)_3D\.geojson$"
    match = re.match(pattern, target_file)
    if match:
        return match.group(1), n_sources
    else:
        return None, n_sources

def extract_years_range(s):
    """
    Extracts two years (YYYY) from a string and returns a tuple (start_year, end_year) ordered.
    If less than two years are found, returns None.
    """
    years = re.findall(r'[1-3][0-9]{3}', s)
    print(f"Extracted years from '{s}': {years}")
    if len(years) < 2:
        return None
    years = sorted([int(y) for y in years])
    return (str(years[0]), str(years[1]))

if __name__ == "__main__":
    # Example usage
    #folder_out = "/home/massimo/Scrivania/test/VSM_output/source_penny_sc/S1_20221224_20230927_VSM"
    #component = find_source_component(folder_out)
    #if component:
    #    print(f"Extracted component: {component}")
    #else:
    #    print("No matching source component found.")
    s = "TS_INGV_ITA_S-1_2016_2023_DCL.shp"
    print(extract_years_range(s))
