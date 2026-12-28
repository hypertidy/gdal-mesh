// Reading and writing a mesh directory: tables as OGR layers, one dataset per
// table, plus a JSON manifest. FORMAT.md is the spec.
#ifndef GDAL_MESH_MESHIO_HPP
#define GDAL_MESH_MESHIO_HPP

#include <map>
#include <memory>
#include <string>

#include "pool.hpp"

#include "cpl_json.h"
#include "gdal_priv.h"
#include "gdalalgorithm.h"
#include "ogrsf_frmts.h"

namespace gdalmesh
{

constexpr const char *FORMAT_VERSION = "0.1.0-draft";
constexpr const char *MANIFEST_NAME = "manifest.json";

// Writes tables, each with an OGR driver, into one directory.
class MeshWriter
{
  public:
    // osFormat: an OGR driver name, or empty for Parquet, else CSV. An
    // existing directory is an error, unless bOverwrite and it is a mesh.
    bool Open(const std::string &osDir, const std::string &osFormat,
              bool bOverwrite);

    // The features table is written as the layer is read. It has columns
    // feature and fid, then the source fields.
    bool StartFeatures(const OGRFeatureDefn *poSrcDefn);
    bool AddFeature(int32_t feature, const OGRFeature *poSrc);

    bool Finish(const Pool &pool, const OGRSpatialReference *poSRS,
                const std::string &osLayer);

  private:
    std::string Path(const std::string &osFile) const;
    std::unique_ptr<GDALDataset> Create(const char *pszName, OGRLayer *&poLayer);
    bool Close(std::unique_ptr<GDALDataset> poDS, const char *pszName);

    GDALDriver *m_driver = nullptr;
    std::string m_dir;
    std::string m_ext;
    std::map<std::string, std::string> m_tables;
    std::map<std::string, std::string> m_renamed;  // source field -> column
    std::unique_ptr<GDALDataset> m_features;
    OGRLayer *m_featureLayer = nullptr;
    int64_t m_nFeatures = 0;
};

// An open mesh directory.
struct MeshDir
{
    std::string dir;
    CPLJSONObject manifest;
    std::map<std::string, std::string> tables;

    bool Open(const std::string &osDir);
    std::unique_ptr<GDALDataset> OpenTable(const std::string &osName) const;

    // The vertices table as a point layer in the mesh's CRS, with all its
    // columns still there as fields.
    std::unique_ptr<GDALDataset> OpenVerticesAsPoints() const;
};

// True if osPath is a directory whose manifest says it is a mesh.
bool IsMeshDirectory(const std::string &osPath);

GDALAlgorithm *NewCreateAlgorithm();
GDALAlgorithm *NewInfoAlgorithm();

}  // namespace gdalmesh

#endif
