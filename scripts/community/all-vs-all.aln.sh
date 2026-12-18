#!/bin/bash
#SBATCH --job-name=wfmash_aln
#SBATCH --output=wfmash_aln_%A_%a.log
#SBATCH --error=wfmash_aln_%A_%a.err
#SBATCH --cpus-per-task=48
#SBATCH --mem=256G
#SBATCH --time=24:00:00

# Check if required parameters are provided
if [ -z "$1" ] || [ -z "$2" ] || [ -z "$3" ] || [ -z "$4" ] || [ -z "$5" ] || [ -z "$6" ] || [ -z "$7" ] || [ -z "$8" ]; then
    echo "ERROR: Missing required parameters"
    echo "Usage: sbatch --array=START-END $0 /path/to/pairs_file.txt /path/to/output/dir /path/to/queries_list.txt /path/to/targets_list.txt /path/to/map/dir /path/to/wfmash p P"
    echo "  pairs_file.txt: File containing target-query pairs (one per line, space separated indices)"
    echo "  queries_list.txt: File containing full paths to query files (one per line)"
    echo "  targets_list.txt: File containing full paths to target files (one per line)"
    exit 1
fi

# Setup paths
PAIRS_FILE="$1"
OUTPUT_DIR="$2"
QUERY_LIST_PATH="$3"
TARGET_LIST_PATH="$4"
MAP_DIR="$5"
WFMASH="$6"
PERC_ID="$7"
MAP_MAX_LEN="$8"

# Validate files exist
if [ ! -f "${PAIRS_FILE}" ]; then
    echo "ERROR: Pairs file not found: ${PAIRS_FILE}"
    exit 1
fi

if [ ! -f "${QUERY_LIST_PATH}" ]; then
    echo "ERROR: Query list file not found: ${QUERY_LIST_PATH}"
    exit 1
fi
if [ ! -f "${TARGET_LIST_PATH}" ]; then
    echo "ERROR: Target list file not found: ${TARGET_LIST_PATH}"
    exit 1
fi

# Get total pairs for validation
TOTAL_PAIRS=$(wc -l < "${PAIRS_FILE}")

# Get the SLURM array task ID - this is set by the --array parameter
if [ -z "${SLURM_ARRAY_TASK_ID}" ]; then
    echo "ERROR: This script must be run as a SLURM array job"
    exit 1
fi

# Use SLURM_ARRAY_TASK_ID directly as the pair index
PAIR_INDEX="${SLURM_ARRAY_TASK_ID}"

# Validate the pair index is within range
if [ ${PAIR_INDEX} -lt 1 ] || [ ${PAIR_INDEX} -gt ${TOTAL_PAIRS} ]; then
    echo "ERROR: Pair index ${PAIR_INDEX} out of range (1-${TOTAL_PAIRS})"
    exit 1
fi

# Get the target and query indices for this job
PAIR=$(sed -n "${PAIR_INDEX}p" "${PAIRS_FILE}")
QUERY_INDEX=$(echo ${PAIR} | awk '{print $1}')
TARGET_INDEX=$(echo ${PAIR} | awk '{print $2}')

if [ -z "${QUERY_INDEX}" ] || [ -z "${TARGET_INDEX}" ]; then
    echo "ERROR: Invalid pair format at line ${PAIR_INDEX}: '${PAIR}'"
    exit 1
fi

echo "Query index: ${QUERY_INDEX}, Target index: ${TARGET_INDEX}"

# Get the query and target file paths from their respective list files
# We assume indices start from 1 in the pairs file
QUERY_PATH=$(sed -n "${QUERY_INDEX}p" "${QUERY_LIST_PATH}")
TARGET_PATH=$(sed -n "${TARGET_INDEX}p" "${TARGET_LIST_PATH}")

if [ -z "${QUERY_PATH}" ]; then
    echo "ERROR: Could not find query path at index ${QUERY_INDEX}"
    exit 1
fi
if [ -z "${TARGET_PATH}" ]; then
    echo "ERROR: Could not find target path at index ${TARGET_INDEX}"
    exit 1
fi

# Verify paths exist
if [ ! -f "${QUERY_PATH}" ]; then
    echo "ERROR: Query file does not exist: ${QUERY_PATH}"
    exit 1
fi
if [ ! -f "${TARGET_PATH}" ]; then
    echo "ERROR: Target file does not exist: ${TARGET_PATH}"
    exit 1
fi

TARGET_NAME=$(basename ${TARGET_PATH} .fa.gz)
LOCAL_TARGET_PATH="${TARGET_NAME}.fa.gz"
LOCAL_TARGET_FAI_PATH="${TARGET_NAME}.fa.gz.fai"
LOCAL_TARGET_GZI_PATH="${TARGET_NAME}.fa.gz.gzi"

QUERY_NAME=$(basename ${QUERY_PATH} .fa.gz)
LOCAL_QUERY_PATH="${QUERY_NAME}.fa.gz"
LOCAL_QUERY_FAI_PATH="${QUERY_NAME}.fa.gz.fai"
LOCAL_QUERY_GZI_PATH="${QUERY_NAME}.fa.gz.gzi"

# Create a unique temporary directory
TEMP_DIR=$(mktemp -d -p /scratch "${TARGET_NAME}-vs-${QUERY_NAME}_${SLURM_ARRAY_TASK_ID}_XXXXXX")

# Change to the temporary directory
cd "${TEMP_DIR}" || { echo "ERROR: Failed to change directory to ${TEMP_DIR}"; exit 1; }
echo "Created temporary directory: ${TEMP_DIR}"

# Create output directory if it doesn't exist
mkdir -p ${OUTPUT_DIR}

# Function to copy file if it doesn't exist or sizes differ
copy_if_needed() {
    local src="$1"
    local dst="$2"
    
    if [ ! -f "${dst}" ] || [ -f "${src}" -a $(stat -c%s "${src}") -ne $(stat -c%s "${dst}" 2>/dev/null || echo 0) ]; then
        if [ -f "${src}" ]; then
            echo "Copying $(basename ${src}) to scratch..."
            cp "${src}" "${dst}"
            
            # Verify file size
            local src_size=$(stat -c%s "${src}")
            local dst_size=$(stat -c%s "${dst}")
            if [ ${src_size} -ne ${dst_size} ]; then
                echo "ERROR: File size mismatch after copying $(basename ${src}). Source: ${src_size} bytes, Destination: ${dst_size} bytes"
                exit 1
            fi
        else
            echo "ERROR: File not found: ${src}"
            exit 1
        fi
    else
        echo "File $(basename ${dst}) already exists with correct size"
    fi
}

# Copy files and indexes with check
copy_if_needed "${TARGET_PATH}" "${LOCAL_TARGET_PATH}"
copy_if_needed "${TARGET_PATH}.fai" "${LOCAL_TARGET_FAI_PATH}"
copy_if_needed "${TARGET_PATH}.gzi" "${LOCAL_TARGET_GZI_PATH}"

copy_if_needed "${QUERY_PATH}" "${LOCAL_QUERY_PATH}"
copy_if_needed "${QUERY_PATH}.fai" "${LOCAL_QUERY_FAI_PATH}"
copy_if_needed "${QUERY_PATH}.gzi" "${LOCAL_QUERY_GZI_PATH}"

echo "Processing: ${QUERY_NAME} vs ${TARGET_NAME}"

# Run wfmash
\time -v $WFMASH ${LOCAL_TARGET_PATH} ${LOCAL_QUERY_PATH} --quiet -t 48 -p $PERC_ID -P $MAP_MAX_LEN -i ${MAP_DIR}/${QUERY_NAME}-vs-${TARGET_NAME}.p$PERC_ID.P$MAP_MAX_LEN.map.paf > ${QUERY_NAME}-vs-${TARGET_NAME}.p$PERC_ID.P$MAP_MAX_LEN.aln.paf
mv ${QUERY_NAME}-vs-${TARGET_NAME}.p$PERC_ID.P$MAP_MAX_LEN.aln.paf ${OUTPUT_DIR}

# Clean up
echo "Cleaning up temporary directory..."
cd /scratch  # Move out of the directory before removing it
rm -rf "${TEMP_DIR}"

echo "Job completed successfully"
