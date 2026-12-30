// Registers the MESH driver, which opens a mesh directory as a vector dataset
// with one layer per table, and its "gdal driver mesh ..." algorithms.
#include "meshio.hpp"

namespace
{

class MeshDataset final : public GDALDataset
{
  public:
    static GDALDataset *Open(GDALOpenInfo *poOpenInfo)
    {
        if (!gdalmesh::IsMeshDirectory(poOpenInfo->pszFilename))
            return nullptr;
        if (poOpenInfo->eAccess == GA_Update)
        {
            CPLError(CE_Failure, CPLE_NotSupported,
                     "The MESH driver opens meshes read-only");
            return nullptr;
        }
        gdalmesh::MeshDir mesh;
        if (!mesh.Open(poOpenInfo->pszFilename))
            return nullptr;
        auto poDS = std::make_unique<MeshDataset>();
        for (const auto &kv : mesh.tables)
        {
            auto poTable = kv.first == "vertices" ? mesh.OpenVerticesAsPoints()
                                                  : mesh.OpenTable(kv.first);
            if (!poTable || poTable->GetLayerCount() != 1)
                return nullptr;
            poDS->m_tables.push_back(std::move(poTable));
        }
        for (const char *pszKey : {"mesh_format", "form", "vertex_identity",
                                   "crs"})
            poDS->SetMetadataItem(pszKey,
                                  mesh.manifest.GetString(pszKey).c_str());
        poDS->SetDescription(poOpenInfo->pszFilename);
        return poDS.release();
    }

    int GetLayerCount() const override
    {
        return static_cast<int>(m_tables.size());
    }

    const OGRLayer *GetLayer(int i) const override
    {
        if (i < 0 || i >= GetLayerCount())
            return nullptr;
        return m_tables[static_cast<size_t>(i)]->GetLayer(0);
    }

    using GDALDataset::GetLayer;

  private:
    std::vector<std::unique_ptr<GDALDataset>> m_tables;
};

int Identify(GDALOpenInfo *poOpenInfo)
{
    return gdalmesh::IsMeshDirectory(poOpenInfo->pszFilename);
}

GDALAlgorithm *InstantiateAlgorithm(const std::vector<std::string> &aosPath)
{
    if (aosPath.size() != 1)
        return nullptr;
    if (aosPath[0] == "create")
        return gdalmesh::NewCreateAlgorithm();
    if (aosPath[0] == "dissolve")
        return gdalmesh::NewDissolveAlgorithm();
#ifdef MESH_HAVE_ARROW
    if (aosPath[0] == "export")
        return gdalmesh::NewExportAlgorithm();
#endif
    if (aosPath[0] == "info")
        return gdalmesh::NewInfoAlgorithm();
    if (aosPath[0] == "refine")
        return gdalmesh::NewRefineAlgorithm();
    return nullptr;
}

}  // namespace

extern "C" void CPL_DLL GDALRegisterMe();
extern "C" void CPL_DLL GDALRegister_MESH();

// GDAL looks for GDALRegister_MESH first in a plugin named gdal_MESH.
void GDALRegister_MESH()
{
    GDALRegisterMe();
}

void GDALRegisterMe()
{
    if (!GDAL_CHECK_VERSION("MESH driver") || GDALGetDriverByName("MESH"))
        return;
    auto poDriver = new GDALDriver();
    poDriver->SetDescription("MESH");
    poDriver->SetMetadataItem(GDAL_DCAP_VECTOR, "YES");
    poDriver->SetMetadataItem(GDAL_DMD_LONGNAME, "Vertex pool and mesh tables");
    poDriver->SetMetadataItem(GDAL_DMD_HELPTOPIC,
                              "https://github.com/hypertidy/gdal-mesh");
    poDriver->pfnIdentify = Identify;
    poDriver->pfnOpen = MeshDataset::Open;
    poDriver->pfnInstantiateAlgorithm = InstantiateAlgorithm;
    poDriver->DeclareAlgorithm({"create"});
    poDriver->DeclareAlgorithm({"dissolve"});
#ifdef MESH_HAVE_ARROW
    poDriver->DeclareAlgorithm({"export"});
#endif
    poDriver->DeclareAlgorithm({"info"});
    poDriver->DeclareAlgorithm({"refine"});
    GetGDALDriverManager()->RegisterDriver(poDriver);
}
