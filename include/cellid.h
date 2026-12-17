/*
 * Cell-ID as a library: its public interface (docs/developer/reorganization.md,
 * "The public interface"). It grows in stage 2 of the reorganization; for now
 * it has only the status that functions return instead of calling exit().
 */

#ifndef CELLID_H
#define CELLID_H

/**
 * @brief How a function of Cell-ID ended.
 *
 * The values are the exit codes of `cell` (docs/user/running.md, C06), so the
 * program returns the status as it is.
 */
typedef enum {
    CELLID_OK = 0,               /**< Done. */
    CELLID_ERR_PARAMETERS = 2,   /**< The parameters file has errors. */
    CELLID_ERR_LIST_LENGTHS = 3, /**< The lists have different lengths. */
    CELLID_ERR_IMAGE = 4,        /**< An image cannot be opened. */
    CELLID_ERR_TIME = 5,         /**< A flat image has no acquisition time. */
    CELLID_ERR_IMAGE_SIZES = 6,  /**< Images of different sizes. */
    CELLID_ERR_FILE = 7,         /**< A file cannot be opened. */
    CELLID_ERR_LIST = 8,         /**< A list is beyond Cell-ID's limits or is not a list. */
    CELLID_ERR_INTERNAL = 9      /**< An internal error of Cell-ID. */
} cellid_status;

#endif
