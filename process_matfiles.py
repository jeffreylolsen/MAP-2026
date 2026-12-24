import sys
import site

site.addsitedir(site.getusersitepackages())

import pandas as pd
import numpy as np
from scipy.io import loadmat
import psutil
import concurrent.futures

## Directory of all .MAT files
matdata_dir = "./data/matfiles"

## File with variable details
varfile = pd.read_csv("./matfile_variables.csv")

## Disposition
disposition = pd.read_csv("./data/disposition.csv")

## Subject drive info (including fatigue)
subj_drives = pd.read_csv("./data/subject_drive_info.csv")

## All analyses should only use files marked "Reduced"
reduced_disp = disposition[disposition["Reduced"] == "X"]

## Variable maps
task_map = pd.read_excel(
    "./variable_maps.xlsx",
    sheet_name="Task_Available",
    keep_default_na=False,
    index_col="key",
).to_dict()["value"]
event_map = pd.read_excel(
    "./variable_maps.xlsx",
    sheet_name="EventName",
    keep_default_na=False,
    index_col="key",
).to_dict()["value"]

## Add .mat to DAQs so they can be read from the mat data directory, reset index to facilitate looping
reduced_disp = reduced_disp.assign(
    MatName=reduced_disp["DaqName"].str[:-4] + ".mat"
).reset_index(0, drop=True)

# Names of variables to extract, order does not matter since final_df is ordered at end
variable_names = dict(
    zip(
        varfile["Variable Names"].dropna(),
        varfile["Original Names"].dropna(),
    )
)


# Read in each matfile
def process_file(i):

    # Only add valid subjects (those with drive-level info in subj_drives)
    if int(reduced_disp["Subject"][i]) not in subj_drives["subject_id"].values:
        return None, None

    ## Read current mat file
    fname = matdata_dir + "/" + reduced_disp["MatName"][i]
    try:
        data = loadmat(fname)
        msg = f"Successfully read {fname} ({i + 1}/{reduced_disp.shape[0] - 1})"
    except FileNotFoundError:
        msg = (
            f"Skipping {fname}: File not found "
            + f"({i + 1}/{reduced_disp.shape[0] - 1})"
        )
        return None, msg

    # Initialize variable series
    variable_series = {}

    ## Full lat pos (of vehicle) series (shaped differently so taken differently)
    ## And road width to compare to lane deviation
    variable_series["Vehicle_Lat_Dev"] = data["elemDataI"][
        "SCC_Lane_Deviation"
    ][0][0][:, 1].flatten()
    variable_series["Road_Width"] = data["elemDataI"]["SCC_Lane_Deviation"][0][
        0
    ][:, 2].flatten()

    # Code task availability from LogStream
    variable_series["Task_Available"] = (
        pd.Series(
            data["elemDataI"]["SCC_LogStreams"][0][0][:, 2]
            .flatten()
            .astype(int)
        )
        .map(task_map)
        .fillna("None")
    )

    # Code event names from LogStream
    variable_series["EventName"] = (
        pd.Series(
            data["elemDataI"]["SCC_LogStreams"][0][0][:, 1]
            .flatten()
            .astype(int)
        )
        .map(event_map)
        .fillna("None")
    )

    # Get number of frames
    nstep = variable_series["Vehicle_Lat_Dev"].shape[0]

    for key, val in variable_names.items():
        try:
            variable_series[key] = data["elemDataI"][val][0][0].flatten()
        except ValueError:
            variable_series[key] = np.repeat(99, nstep)

    ## Assemble DF w/ Subject and Drive metadata
    df = pd.DataFrame(variable_series)
    df.insert(0, "Subject", np.repeat(reduced_disp["Subject"][i], nstep))
    df.insert(1, "Drive", np.repeat(reduced_disp["DriveN"][i], nstep))
    df["DaqName"] = np.repeat(reduced_disp["MatName"][i][:-4], nstep)

    # Convert eyelid closed variables to boolean
    for side in ["Left", "Right"]:
        df[f"{side}_Eyelid_Closed"] = (
            df[f"{side}_Eyelid_Closed"]
            .apply(
                lambda x: (
                    x[0] if isinstance(x, np.ndarray) and len(x) > 0 else x
                )
            )
            .astype("string")
            .str.lower()
            .map({"true": True, "false": False})
            .astype("boolean")
        )
    return df, msg


# Calculate the number of concurrent processes to run
num_processes = max(
    1,  # Ensure at least one process
    min(
        (psutil.virtual_memory().available - (3 * 1024**3))
        // int(1.5 * 1024**3),
        psutil.cpu_count() - 1,  # Ensure at least one free CPU thread
    ),
)


# Process each matfile in parallel
def loop():
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=num_processes
    ) as executor:
        for df, msg in executor.map(
            process_file, range(reduced_disp.shape[0] - 1)
        ):
            if df is not None:
                temp_df.append(df)
            if msg is not None:
                print(msg)


if __name__ == "__main__":

    ## Initialize array of matfile timeseries
    temp_df = []

    # Run matfile processing
    loop()

    ## Concatenate all matfile dataframes into one
    final_df = pd.concat(temp_df, ignore_index=True)[
        varfile["Ordered Columns"].tolist()
    ]
    del temp_df

    # Add fatigue and BAC info
    # NOTE NA values in some cases on restarts because they weren't asked again
    # before the second Daq, currently this is unhandled
    print("Processing fatigue, RTD, and BAC info...")
    subj_drives["DaqName"] = subj_drives["Daq"].str[:-4]
    subj_drives = subj_drives.loc[
        :, ["DaqName", "rtd", "csra_kss_score", "start_BAC"]
    ].rename(
        columns={
            "rtd": "Ready_to_Drive",
            "csra_kss_score": "KSS_Score",
            "start_BAC": "Start_BAC",
        }
    )
    subj_drives["Ready_to_Drive"] = subj_drives["Ready_to_Drive"] == 1
    final_df = pd.merge(final_df, subj_drives, on="DaqName", how="left")

    # Make factor variables
    print("Converting to factor variables...")
    for col in [
        "DaqName",
        "Subject",
        "Drive",
        "Task_Available",
        "EventName",
    ]:
        final_df[col] = final_df[col].astype("category")

    print("Writing output...")
    final_df.to_feather("./data/non_aug_data.feather")
