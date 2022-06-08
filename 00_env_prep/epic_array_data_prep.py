import pathlib
import csv
import shutil

data_dir = pathlib.Path("../data/")
epic_dir = pathlib.Path(data_dir, "RE_EPIC_DataSend_20220530")
champ_dir = pathlib.Path(data_dir, "combined_idat")
champ_dir.mkdir(exist_ok=True, parents=True)
csv_file = pathlib.Path(champ_dir, "sample.csv")


for f in pathlib.Path(epic_dir, "Data").iterdir():
    if f.is_dir():
        for file in f.iterdir():
            if file.is_file() and file.suffix == ".idat":
                output_file = pathlib.Path(champ_dir, file.name)
                if not output_file.exists():
                    shutil.copy(file, output_file)

if not csv_file.exists():
    shutil.copy(pathlib.Path(epic_dir, "sample_information", "RE_Catapult_EPIC_SampleSheet_20220530.csv"), csv_file)

# Don't think this is required any more
# with csv_file.open("wt") as c:
#     csv_writer = csv.writer(c, delimiter=" ", quotechar="|", quoting=csv.QUOTE_MINIMAL)
#     csv_writer.writerow(
#         [
#             "Sample_Name",
#             "Sample_Plate",
#             "Sample_Group",
#             "Pool_ID",
#             "Project",
#             "Sample_Well",
#             "Sentrix_ID" "Sentrix_Position",
#         ]
#     )
#     for i, f in enumerate(champ_dir.iterdir()):
#         if ".idat" in f.name:
#             sentrix_id = f.name.split("_")[0]
#             sentrix_position = f.name.split("_")[1]
#             base_name = f"{sentrix_id}_{sentrix_position}"
#             sample_name = i + 1
#             csv_writer.writerow([sample_name, "", "Group1", sentrix_id, sentrix_position, base_name])
