import geopandas as gpd
from pathlib import Path
from datetime import datetime, time
from typing import Union


class ShapefilePEOSProcessor:
    """
    A class to process shapefiles by adding metadata fields: time_start, time_end, hour_start, hour_end, source, and position.
    """

    def __init__(self, input_dir: Union[str, Path], time_start: str, time_end: str, hour_start: str, hour_end: str, source: str, position: str):
        """
        Initializes the processor with metadata to be added to each shapefile.

        Args:
            input_dir (str or Path): Directory containing shapefiles.
            time_start (str): Start date in format 'YYYY-MM-DD'.
            time_end (str): End date in format 'YYYY-MM-DD'.
            hour_start (str): Start time in format 'HH:MM:SS'.
            hour_end (str): End time in format 'HH:MM:SS'.
            source (str): Data source identifier.
            position (str): Geographical position identifier.
        """
        self.input_dir = input_dir
        self.time_start = time_start
        self.time_end = time_end
        self.hour_start = hour_start
        self.hour_end = hour_end
        self.source = source
        self.position = position

    @property
    def input_dir(self) -> Path:
        return self._input_dir

    @input_dir.setter
    def input_dir(self, value: Union[str, Path]):
        if isinstance(value, (str, Path)):
            self._input_dir = Path(value)
        else:
            raise TypeError("input_dir must be a string or Path object.")

    @property
    def time_start(self) -> str:
        return self._time_start

    @time_start.setter
    def time_start(self, value: str):
        self._time_start = self._validate_time(value)

    @property
    def time_end(self) -> str:
        return self._time_end

    @time_end.setter
    def time_end(self, value: str):
        self._time_end = self._validate_time(value)

    @property
    def hour_start(self) -> str:
        return self._hour_start

    @hour_start.setter
    def hour_start(self, value: str):
        self._hour_start = self._validate_hour(value)

    @property
    def hour_end(self) -> str:
        return self._hour_end

    @hour_end.setter
    def hour_end(self, value: str):
        self._hour_end = self._validate_hour(value)

    @property
    def source(self) -> str:
        return self._source

    @source.setter
    def source(self, value: str):
        self._source = value

    @property
    def position(self) -> str:
        return self._position

    @position.setter
    def position(self, value: str):
        self._position = value

    def _validate_hour(self, hour: str) -> str:
        """
        Validates and formats the hour string to HH:MM:SS.

        Args:
            hour (str): A string in 'HH:MM:SS' format.

        Returns:
            str: Validated and formatted hour string.

        Raises:
            ValueError: If the hour format is invalid.
            TypeError: If the input is not a string.
        """
        if isinstance(hour, str):
            try:
                parsed_time = datetime.strptime(hour, "%H:%M:%S").time()
                return parsed_time.strftime("%H:%M:%S")
            except ValueError:
                raise ValueError(f"Invalid hour format: {hour}. Expected format is 'HH:MM:SS'.")
        elif isinstance(hour, time):
            return hour.strftime("%H:%M:%S")
        else:
            raise TypeError("hour must be a string in 'HH:MM:SS' format or a datetime.time object.")
        
    def _validate_time(self, date_str: str) -> str:
        """
        Validates and formats a date string to 'YYYY-MM-DD'.

        Args:
            date_str (str): A string in 'YYYY-MM-DD' format.

        Returns:
            str: Validated and formatted date string.

        Raises:
            ValueError: If the date format is invalid.
            TypeError: If the input is not a string.
        """
        if isinstance(date_str, str):
            try:
                parsed_date = datetime.strptime(date_str, "%Y-%m-%d").date()
                return parsed_date.strftime("%Y-%m-%d")
            except ValueError:
                raise ValueError(f"Invalid date format: {date_str}. Expected format is 'YYYY-MM-DD'.")
        elif isinstance(date_str, datetime):
            return date_str.date().strftime("%Y-%m-%d")
        else:
            raise TypeError("date_str must be a string in 'YYYY-MM-DD' format or a datetime object.")

    def process(self):
        """
        Processes all shapefiles in the input directory by adding the metadata columns.

        Each output file is saved with a '_PEOS' suffix in the same directory.
        """
        for shp_file in self.input_dir.glob("*.shp"):
            if "_PEOS" in shp_file.stem:
                continue  # Skip already processed files
            self._process_shapefile(shp_file)

    def _process_shapefile(self, shp_path: Path):
        """
        Adds metadata fields to a single shapefile and writes the output.

        Args:
            shp_path (Path): The path to the input shapefile.
        """
        gdf = gpd.read_file(shp_path)
        gdf["time_start"] = self.time_start
        gdf["time_end"] = self.time_end
        gdf["hour_start"] = self.hour_start
        gdf["hour_end"] = self.hour_end
        gdf["source"] = self.source
        gdf["position"] = self.position

        output_path = shp_path.with_name(shp_path.stem + "_PEOS.shp")
        gdf.to_file(output_path)
        print(f"Created: {output_path}")

if __name__ == "__main__":
    processor = ShapefilePEOSProcessor(
        input_dir="/home/massimo/Scrivania/test/VSM_output/test_20221224_20230927",
        time_start="2023-07-30",
        time_end="2025-07-31",
        hour_start="14:45:00",
        hour_end="15:45:00",
        source="radar_source_x",
        position="campi_flegrei"
    )
    processor.process()