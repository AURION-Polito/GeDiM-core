// _LICENSE_HEADER_
//
// Copyright (C) 2019 - 2025.
// Terms register on the GPL-3.0 license.
//
// This file can be redistributed and/or modified under the license terms.
//
// See top level LICENSE file for more details.
//
// This file can be used citing references in CITATION.cff file.

#include "OctatreeUtilities.hpp"

#include "MeshUtilities.hpp"

namespace Gedim
{
namespace OctatreeUtilities
{
// ***************************************************************************
void initialize_data(const Gedim::GeometryUtilities geometry_utilities,
                     const Gedim::MeshMatricesDAO &mesh,
                     Gedim::OctatreeUtilities::Octatree &data,
                     const unsigned int &gap)
{
    data.cell3Ds.resize(mesh.Cell3DTotalNumber());
    data.cell2Ds.resize(mesh.Cell2DTotalNumber());
    data.cell1Ds.resize(mesh.Cell1DTotalNumber());

    data.gap = gap;

    for (unsigned int c = 0; c < mesh.Cell1DTotalNumber(); c++)
    {
        data.cell1Ds[c].level = 0;
        data.cell1Ds[c].father = std::numeric_limits<unsigned int>::max();
        data.cell1Ds[c].mid_point_id = std::numeric_limits<unsigned int>::max();
        data.cell1Ds[c].cut = false;
        data.cell1Ds[c].children = {std::numeric_limits<unsigned int>::max(), std::numeric_limits<unsigned int>::max()};
    }

    for (unsigned int c = 0; c < mesh.Cell2DTotalNumber(); c++)
    {
        if (mesh.Cell2DNumberVertices(c) != 4)
            throw std::runtime_error("not considered case");

        for (unsigned int v = 0; v < 4; v++)
        {
            data.cell2Ds[c].edges[v] = mesh.Cell2DEdge(c, v);
            data.cell2Ds[c].vertices[v] = mesh.Cell2DVertex(c, v);
        }

        data.cell2Ds[c].barycenter = geometry_utilities.PolygonBarycenter(mesh.Cell2DVerticesCoordinates(c));
        data.cell2Ds[c].father = std::numeric_limits<unsigned int>::max();
        data.cell2Ds[c].cut = false;
    }

    for (unsigned int c = 0; c < mesh.Cell3DTotalNumber(); c++)
    {
        if (mesh.Cell3DNumberVertices(c) != 8)
            throw std::runtime_error("not considered case");

        for (unsigned int v = 0; v < 8; v++)
            data.cell3Ds[c].vertices[v] = mesh.Cell3DVertex(c, v);

        for (unsigned int v = 0; v < 12; v++)
        {
            data.cell3Ds[c].edges[v] = mesh.Cell3DEdge(c, v);
        }

        for (unsigned int v = 0; v < 6; v++)
            data.cell3Ds[c].faces[v] = mesh.Cell3DFace(c, v);

        data.cell3Ds[c].barycenter = geometry_utilities.PolyhedronBarycenter(mesh.Cell3DVerticesCoordinates(c));
    }
}
// ***************************************************************************
void extends_cell2Ds(const Gedim::OctatreeUtilities::Octatree &data,
                     const Gedim::MeshMatricesDAO &mesh,
                     const unsigned int &root_edge,
                     const unsigned int &root_vertex,
                     std::list<unsigned int> &extended_vertices,
                     std::list<unsigned int> &extended_edges)
{
    if (!data.cell1Ds[root_edge].cut)
    {
        extended_edges.push_back(root_edge);
        extended_vertices.push_back(root_vertex);
        return;
    }

    if (root_vertex == mesh.Cell1DOrigin(data.cell1Ds[root_edge].children[0]) ||
        root_vertex == mesh.Cell1DEnd(data.cell1Ds[root_edge].children[0]))
    {
        extends_cell2Ds(data, mesh, data.cell1Ds[root_edge].children[0], root_vertex, extended_vertices, extended_edges);

        if (root_vertex == mesh.Cell1DOrigin(data.cell1Ds[root_edge].children[0]))
            extends_cell2Ds(data,
                            mesh,
                            data.cell1Ds[root_edge].children[1],
                            mesh.Cell1DEnd(data.cell1Ds[root_edge].children[0]),
                            extended_vertices,
                            extended_edges);
        else
            extends_cell2Ds(data,
                            mesh,
                            data.cell1Ds[root_edge].children[1],
                            mesh.Cell1DOrigin(data.cell1Ds[root_edge].children[0]),
                            extended_vertices,
                            extended_edges);
    }
    else
    {
        extends_cell2Ds(data, mesh, data.cell1Ds[root_edge].children[1], root_vertex, extended_vertices, extended_edges);

        if (root_vertex == mesh.Cell1DOrigin(data.cell1Ds[root_edge].children[1]))
            extends_cell2Ds(data,
                            mesh,
                            data.cell1Ds[root_edge].children[0],
                            mesh.Cell1DEnd(data.cell1Ds[root_edge].children[1]),
                            extended_vertices,
                            extended_edges);
        else
            extends_cell2Ds(data,
                            mesh,
                            data.cell1Ds[root_edge].children[0],
                            mesh.Cell1DOrigin(data.cell1Ds[root_edge].children[1]),
                            extended_vertices,
                            extended_edges);
    }
}
// ***************************************************************************
void extends_edges_cell3Ds(const Gedim::OctatreeUtilities::Octatree &data, const unsigned int &root_edge, std::set<unsigned int> &extended_edges)
{
    if (!data.cell1Ds[root_edge].cut)
    {
        extended_edges.insert(root_edge);
        return;
    }

    extends_edges_cell3Ds(data, data.cell1Ds[root_edge].children[0], extended_edges);
    extends_edges_cell3Ds(data, data.cell1Ds[root_edge].children[1], extended_edges);
}
// ***************************************************************************
void extends_faces_cell3Ds(const Gedim::OctatreeUtilities::Octatree &data, const unsigned int &root_face, std::set<unsigned int> &extended_faces)
{
    if (!data.cell2Ds[root_face].cut)
    {
        extended_faces.insert(root_face);
        return;
    }

    extends_faces_cell3Ds(data, data.cell2Ds[root_face].children[0], extended_faces);
    extends_faces_cell3Ds(data, data.cell2Ds[root_face].children[1], extended_faces);
    extends_faces_cell3Ds(data, data.cell2Ds[root_face].children[2], extended_faces);
    extends_faces_cell3Ds(data, data.cell2Ds[root_face].children[3], extended_faces);
}
// ***************************************************************************
void octatree_refinement(const Gedim::GeometryUtilities geometry_utilities,
                         std::vector<unsigned int> &ids_to_refine,
                         Gedim::MeshMatrices &mesh_data,
                         Gedim::MeshMatricesDAO &mesh,
                         Gedim::OctatreeUtilities::Octatree &data)
{
    unsigned int num_cells_to_refine = ids_to_refine.size();
    for (unsigned int cell_id = 0; cell_id < num_cells_to_refine; cell_id++)
    {
        const unsigned int id_to_refine = ids_to_refine[cell_id];
        if (!mesh.Cell3DIsActive(id_to_refine))
            continue;

        std::vector<unsigned int> cell3Ds_faces = mesh.Cell3DFaces(id_to_refine);

        const unsigned int internal_point_id = mesh.Cell0DAppend(1);
        mesh.Cell0DSetState(internal_point_id, true);
        mesh.Cell0DInsertCoordinates(internal_point_id, data.cell3Ds[id_to_refine].barycenter);
        mesh.Cell0DSetMarker(internal_point_id, 0);

        // Divide edges
        std::array<unsigned int, 12> mid_point_id;
        std::array<std::array<unsigned int, 2>, 12> sub_edges;
        for (unsigned int i = 0; i < 12; i++)
        {
            const unsigned int edge_id = data.cell3Ds[id_to_refine].edges[i];
            const unsigned int level_child = data.cell1Ds[edge_id].level + 1;

            const unsigned int origin_id = mesh.Cell1DOrigin(data.cell3Ds[id_to_refine].edges[i]);
            const unsigned int end_id = mesh.Cell1DEnd(data.cell3Ds[id_to_refine].edges[i]);

            if (!data.cell1Ds[edge_id].cut)
            {
                const unsigned int marker_edge = mesh.Cell1DMarker(edge_id);
                const unsigned int numCell1DNumberNeighbourCell2D = mesh.Cell1DNumberNeighbourCell2D(edge_id);

                const Eigen::Vector3d origin_edge = mesh.Cell0DCoordinates(origin_id);
                const Eigen::Vector3d end_edge = mesh.Cell0DCoordinates(end_id);
                const Eigen::Vector3d mid_point = origin_edge + 0.5 * (end_edge - origin_edge);

                // Add edge mid point
                mid_point_id[i] = mesh.Cell0DAppend(1);
                mesh.Cell0DSetState(mid_point_id[i], true);
                mesh.Cell0DInsertCoordinates(mid_point_id[i], mid_point);
                mesh.Cell0DSetMarker(mid_point_id[i], marker_edge);

                sub_edges[i][0] = mesh.Cell1DAppend(2);
                sub_edges[i][1] = sub_edges[i][0] + 1;

                mesh.Cell1DInsertExtremes(sub_edges[i][0], origin_id, mid_point_id[i]);
                mesh.Cell1DSetState(sub_edges[i][0], true);
                mesh.Cell1DSetMarker(sub_edges[i][0], marker_edge);
                mesh.Cell1DInsertUpdatedCell1D(edge_id, sub_edges[i][0]);
                mesh.Cell1DInitializeNeighbourCell2Ds(sub_edges[i][0], numCell1DNumberNeighbourCell2D);
                data.cell1Ds.push_back(
                    {level_child, edge_id, false, {std::numeric_limits<unsigned int>::max(), std::numeric_limits<unsigned int>::max()}});

                mesh.Cell1DInsertExtremes(sub_edges[i][1], mid_point_id[i], end_id);
                mesh.Cell1DSetState(sub_edges[i][1], true);
                mesh.Cell1DSetMarker(sub_edges[i][1], marker_edge);
                mesh.Cell1DInsertUpdatedCell1D(edge_id, sub_edges[i][1]);
                mesh.Cell1DInitializeNeighbourCell2Ds(sub_edges[i][1], numCell1DNumberNeighbourCell2D);
                data.cell1Ds.push_back(
                    {level_child, edge_id, false, {std::numeric_limits<unsigned int>::max(), std::numeric_limits<unsigned int>::max()}});

                mesh.Cell1DSetState(edge_id, false);
                data.cell1Ds[edge_id].cut = true;
                data.cell1Ds[edge_id].children = sub_edges[i];
                data.cell1Ds[edge_id].mid_point_id = mid_point_id[i];

                std::set<unsigned int> visited_3D_neigh;
                for (unsigned int n = 0; n < numCell1DNumberNeighbourCell2D; n++)
                {
                    if (!mesh.Cell1DHasNeighbourCell2D(edge_id, n))
                        continue;

                    const unsigned int neigh_id = mesh.Cell1DNeighbourCell2D(edge_id, n);
                    mesh.Cell1DInsertNeighbourCell2D(sub_edges[i][0], n, neigh_id);
                    mesh.Cell1DInsertNeighbourCell2D(sub_edges[i][1], n, neigh_id);

                    if (std::find(cell3Ds_faces.begin(), cell3Ds_faces.end(), neigh_id) != cell3Ds_faces.end())
                        continue;

                    const unsigned int local_edge_id = mesh.Cell2DFindEdge(neigh_id, edge_id);

                    unsigned int father_id = mesh.Cell2DEdge(neigh_id, local_edge_id);

                    while (father_id != data.cell2Ds[neigh_id].edges[0] && father_id != data.cell2Ds[neigh_id].edges[1] &&
                           father_id != data.cell2Ds[neigh_id].edges[2] && father_id != data.cell2Ds[neigh_id].edges[3])
                    {
                        father_id = data.cell1Ds[father_id].father;
                    }

                    const unsigned int num_vertices_edges_neigh = mesh.Cell2DNumberEdges(neigh_id);
                    Eigen::MatrixXi verticesAndEdgesIndices = Eigen::MatrixXi::Zero(2, num_vertices_edges_neigh + 1);
                    for (unsigned int v = 0; v < local_edge_id; v++)
                    {
                        verticesAndEdgesIndices(0, v) = mesh.Cell2DVertex(neigh_id, v);
                        verticesAndEdgesIndices(1, v) = mesh.Cell2DEdge(neigh_id, v);
                    }

                    verticesAndEdgesIndices(0, local_edge_id) = mesh.Cell2DVertex(neigh_id, local_edge_id);
                    verticesAndEdgesIndices(0, local_edge_id + 1) = mid_point_id[i];

                    if (mesh.Cell2DVertex(neigh_id, local_edge_id) == origin_id)
                    {
                        verticesAndEdgesIndices(1, local_edge_id) = sub_edges[i][0];
                        verticesAndEdgesIndices(1, local_edge_id + 1) = sub_edges[i][1];
                    }
                    else
                    {
                        verticesAndEdgesIndices(1, local_edge_id) = sub_edges[i][1];
                        verticesAndEdgesIndices(1, local_edge_id + 1) = sub_edges[i][0];
                    }

                    for (unsigned int v = local_edge_id + 1; v < num_vertices_edges_neigh; v++)
                    {
                        verticesAndEdgesIndices(0, v + 1) = mesh.Cell2DVertex(neigh_id, v);
                        verticesAndEdgesIndices(1, v + 1) = mesh.Cell2DEdge(neigh_id, v);
                    }

                    mesh.Cell2DAddVerticesAndEdges(neigh_id, verticesAndEdgesIndices);

                    mesh_data.Cell1DNeighbourCell2Ds[mesh_data.NumberCell1DNeighbourCell2D[edge_id] + n] =
                        std::numeric_limits<unsigned int>::max();

                    const std::vector<unsigned int> neigh_3D = mesh.Cell2DNeighbourCell3Ds(neigh_id);
                    for (unsigned int n3D = 0; n3D < neigh_3D.size(); n3D++)
                    {
                        if (visited_3D_neigh.find(neigh_3D[n3D]) != visited_3D_neigh.end())
                            continue;
                        else
                            visited_3D_neigh.insert(neigh_3D[n3D]);

                        std::vector<unsigned int> vertices_new = mesh.Cell3DVertices(neigh_3D[n3D]);
                        vertices_new.push_back(mid_point_id[i]);
                        std::vector<unsigned int> edges_new = {sub_edges[i][0], sub_edges[i][1]};

                        for (unsigned int k = 0; k < mesh.Cell3DNumberEdges(neigh_3D[n3D]); k++)
                        {
                            if (mesh.Cell3DEdge(neigh_3D[n3D], k) != edge_id)
                                edges_new.push_back(mesh.Cell3DEdge(neigh_3D[n3D], k));
                        }

                        mesh.Cell3DAddEdges(neigh_3D[n3D], edges_new);
                        mesh.Cell3DAddVertices(neigh_3D[n3D], vertices_new);
                    }
                }
            }
            else
            {
                if (origin_id == mesh.Cell1DOrigin(data.cell1Ds[edge_id].children[0]) ||
                    origin_id == mesh.Cell1DEnd(data.cell1Ds[edge_id].children[0]))
                    sub_edges[i] = data.cell1Ds[edge_id].children;
                else
                {
                    sub_edges[i][0] = data.cell1Ds[edge_id].children[1];
                    sub_edges[i][1] = data.cell1Ds[edge_id].children[0];
                }
                mid_point_id[i] = data.cell1Ds[edge_id].mid_point_id;
            }
        }

        // Create Internal edges and points/ Subdivide face 2d
        std::array<unsigned int, 6> barycenter_id;
        std::array<unsigned int, 6> internal_edges;
        std::map<unsigned int, std::vector<unsigned int>> vertices_belongs_to_face;
        std::array<std::array<unsigned int, 4>, 6> internal_face_edges;
        std::map<unsigned int, std::set<unsigned int>> cell1D_neigh_2D;
        for (unsigned int f = 0; f < 6; f++)
        {
            const unsigned int id_face = data.cell3Ds[id_to_refine].faces[f];
            const unsigned int marker_face = mesh.Cell2DMarker(id_face);
            const unsigned int level_child = data.cell2Ds[id_face].level + 1;

            if (!data.cell2Ds[id_face].cut)
            {
                barycenter_id[f] = mesh.Cell0DAppend(1);
                mesh.Cell0DSetState(barycenter_id[f], true);
                mesh.Cell0DInsertCoordinates(barycenter_id[f], data.cell2Ds[id_face].barycenter);
                mesh.Cell0DSetMarker(barycenter_id[f], marker_face);
                data.cell2Ds[id_face].barycenter_id = barycenter_id[f];
            }
            else
                barycenter_id[f] = data.cell2Ds[id_face].barycenter_id;

            internal_edges[f] = mesh.Cell1DAppend(1);
            mesh.Cell1DInsertExtremes(internal_edges[f], barycenter_id[f], internal_point_id);
            mesh.Cell1DSetState(internal_edges[f], true);
            mesh.Cell1DSetMarker(internal_edges[f], 0);
            data.cell1Ds.push_back({level_child,
                                    std::numeric_limits<unsigned int>::max(),
                                    false,
                                    {std::numeric_limits<unsigned int>::max(), std::numeric_limits<unsigned int>::max()}});

            cell1D_neigh_2D.insert({internal_edges[f], {}});

            if (!data.cell2Ds[id_face].cut)
            {

                std::array<Gedim::OctatreeUtilities::Octatree::Cell2D, 4> newCell2Ds;

                for (unsigned int e = 0; e < 4; e++)
                {
                    unsigned int local_id_edge = std::numeric_limits<unsigned int>::max();
                    const auto it = std::find(data.cell3Ds[id_to_refine].edges.begin(),
                                              data.cell3Ds[id_to_refine].edges.end(),
                                              data.cell2Ds[id_face].edges[e]);
                    if (it != data.cell3Ds[id_to_refine].edges.end())
                        local_id_edge = std::distance(data.cell3Ds[id_to_refine].edges.begin(), it);

                    internal_face_edges[f][e] = mesh.Cell1DAppend(1);
                    mesh.Cell1DInsertExtremes(internal_face_edges[f][e], barycenter_id[f], mid_point_id[local_id_edge]);
                    mesh.Cell1DSetState(internal_face_edges[f][e], true);
                    mesh.Cell1DSetMarker(internal_face_edges[f][e], marker_face);
                    data.cell1Ds.push_back({level_child,
                                            std::numeric_limits<unsigned int>::max(),
                                            false,
                                            {std::numeric_limits<unsigned int>::max(), std::numeric_limits<unsigned int>::max()}});
                    cell1D_neigh_2D.insert({internal_face_edges[f][e], {}});
                }

                mesh.Cell2DSetState(id_face, false);

                data.cell2Ds[id_face].internal_edges = internal_face_edges[f];

                for (unsigned int j = 0; j < 4; j++)
                {
                    const unsigned int prev_j = j == 0 ? 3 : j - 1;

                    unsigned int local_id_edge_0 = std::numeric_limits<unsigned int>::max();
                    const auto it_0 = std::find(data.cell3Ds[id_to_refine].edges.begin(),
                                                data.cell3Ds[id_to_refine].edges.end(),
                                                data.cell2Ds[id_face].edges[j]);
                    if (it_0 != data.cell3Ds[id_to_refine].edges.end())
                        local_id_edge_0 = std::distance(data.cell3Ds[id_to_refine].edges.begin(), it_0);

                    unsigned int local_id_edge_3 = std::numeric_limits<unsigned int>::max();
                    const auto it_3 = std::find(data.cell3Ds[id_to_refine].edges.begin(),
                                                data.cell3Ds[id_to_refine].edges.end(),
                                                data.cell2Ds[id_face].edges[prev_j]);
                    if (it_3 != data.cell3Ds[id_to_refine].edges.end())
                        local_id_edge_3 = std::distance(data.cell3Ds[id_to_refine].edges.begin(), it_3);

                    newCell2Ds[j].vertices = {data.cell2Ds[id_face].vertices[j],
                                              mid_point_id[local_id_edge_0],
                                              barycenter_id[f],
                                              mid_point_id[local_id_edge_3]};

                    if (vertices_belongs_to_face.find(data.cell2Ds[id_face].vertices[j]) != vertices_belongs_to_face.end())
                        vertices_belongs_to_face[data.cell2Ds[id_face].vertices[j]].push_back(data.cell2Ds.size());
                    else
                        vertices_belongs_to_face.insert(
                            {data.cell2Ds[id_face].vertices[j], {static_cast<unsigned int>(data.cell2Ds.size())}});

                    if (mesh.Cell1DOrigin(data.cell2Ds[id_face].edges[j]) == data.cell2Ds[id_face].vertices[j] &&
                        mesh.Cell1DEnd(data.cell2Ds[id_face].edges[prev_j]) == data.cell2Ds[id_face].vertices[j])
                        newCell2Ds[j].edges = {sub_edges[local_id_edge_0][0],
                                               internal_face_edges[f][j],
                                               internal_face_edges[f][prev_j],
                                               sub_edges[local_id_edge_3][1]};
                    else if (mesh.Cell1DOrigin(data.cell2Ds[id_face].edges[j]) == data.cell2Ds[id_face].vertices[j] &&
                             mesh.Cell1DOrigin(data.cell2Ds[id_face].edges[prev_j]) == data.cell2Ds[id_face].vertices[j])
                        newCell2Ds[j].edges = {sub_edges[local_id_edge_0][0],
                                               internal_face_edges[f][j],
                                               internal_face_edges[f][prev_j],
                                               sub_edges[local_id_edge_3][0]};
                    else if (mesh.Cell1DEnd(data.cell2Ds[id_face].edges[j]) == data.cell2Ds[id_face].vertices[j] &&
                             mesh.Cell1DEnd(data.cell2Ds[id_face].edges[prev_j]) == data.cell2Ds[id_face].vertices[j])
                        newCell2Ds[j].edges = {sub_edges[local_id_edge_0][1],
                                               internal_face_edges[f][j],
                                               internal_face_edges[f][prev_j],
                                               sub_edges[local_id_edge_3][1]};
                    else if (mesh.Cell1DEnd(data.cell2Ds[id_face].edges[j]) == data.cell2Ds[id_face].vertices[j] &&
                             mesh.Cell1DOrigin(data.cell2Ds[id_face].edges[prev_j]) == data.cell2Ds[id_face].vertices[j])
                        newCell2Ds[j].edges = {sub_edges[local_id_edge_0][1],
                                               internal_face_edges[f][j],
                                               internal_face_edges[f][prev_j],
                                               sub_edges[local_id_edge_3][0]};
                    else
                    {
                        std::cout << mesh.Cell1DOrigin(data.cell2Ds[id_face].edges[j]) << " "
                                  << mesh.Cell1DEnd(data.cell2Ds[id_face].edges[j]) << " "
                                  << mesh.Cell1DOrigin(data.cell2Ds[id_face].edges[prev_j]) << " "
                                  << mesh.Cell1DEnd(data.cell2Ds[id_face].edges[prev_j]) << " "
                                  << data.cell2Ds[id_face].vertices[j] << std::endl;
                        throw std::runtime_error("not valid configuration");
                    }

                    Eigen::MatrixXd coordinates(3, 4);
                    for (unsigned int v = 0; v < 4; v++)
                        coordinates.col(v) << mesh.Cell0DCoordinates(newCell2Ds[j].vertices[v]);

                    newCell2Ds[j].father = id_face;
                    newCell2Ds[j].level = level_child;
                    newCell2Ds[j].barycenter = geometry_utilities.PolygonBarycenter(coordinates);
                    data.cell2Ds.push_back(newCell2Ds[j]);
                    cell1D_neigh_2D[internal_face_edges[f][prev_j]].insert(data.cell2Ds.size() - 1);
                    cell1D_neigh_2D[internal_face_edges[f][j]].insert(data.cell2Ds.size() - 1);
                }

                std::vector<Eigen::MatrixXi> subCells2D(4);
                for (unsigned int i = 0; i < 4; i++)
                {
                    std::list<unsigned int> extended_vertices;
                    std::list<unsigned int> extended_edges;

                    for (unsigned int v = 0; v < 4; v++)
                        extends_cell2Ds(data, mesh, newCell2Ds[i].edges[v], newCell2Ds[i].vertices[v], extended_vertices, extended_edges);

                    subCells2D[i] = Eigen::MatrixXi::Zero(2, extended_vertices.size());

                    unsigned int v = 0;
                    for (unsigned int v_id : extended_vertices)
                        subCells2D[i](0, v++) = v_id;

                    unsigned int e = 0;
                    for (unsigned int e_id : extended_edges)
                        subCells2D[i](1, e++) = e_id;
                }

                const std::vector<unsigned int> newCells2DId = Gedim::MeshUtilities::SplitCell2D(id_face, subCells2D, mesh);
                data.cell2Ds[id_face].cut = true;
                std::copy_n(newCells2DId.begin(), 4, data.cell2Ds[id_face].children.begin());

                const std::vector<unsigned int> neigh_3D = mesh.Cell2DNeighbourCell3Ds(id_face);
                for (unsigned int n3D = 0; n3D < neigh_3D.size(); n3D++)
                {
                    if (!mesh.Cell2DHasNeighbourCell3D(id_face, n3D))
                        continue;

                    if (neigh_3D[n3D] == id_to_refine)
                        continue;

                    const unsigned int local_face_id = mesh.Cell3DFindFace(neigh_3D[n3D], id_face);
                    unsigned int father_id = mesh.Cell3DFace(neigh_3D[n3D], local_face_id);
                    unsigned int level_cell = data.cell2Ds[father_id].level;

                    while (father_id != data.cell3Ds[neigh_3D[n3D]].faces.at(0) &&
                           father_id != data.cell3Ds[neigh_3D[n3D]].faces.at(1) &&
                           father_id != data.cell3Ds[neigh_3D[n3D]].faces.at(2) &&
                           father_id != data.cell3Ds[neigh_3D[n3D]].faces.at(3) &&
                           father_id != data.cell3Ds[neigh_3D[n3D]].faces.at(4) &&
                           father_id != data.cell3Ds[neigh_3D[n3D]].faces.at(5))
                    {
                        father_id = data.cell2Ds[father_id].father;
                        level_cell = data.cell2Ds[father_id].level;
                    }

                    std::vector<unsigned int> vertices_new = mesh.Cell3DVertices(neigh_3D[n3D]);
                    vertices_new.push_back(barycenter_id[f]);
                    std::vector<unsigned int> edges_new = {internal_face_edges[f][0],
                                                           internal_face_edges[f][1],
                                                           internal_face_edges[f][2],
                                                           internal_face_edges[f][3]};
                    std::vector<unsigned int> faces_new = newCells2DId;

                    for (unsigned int k = 0; k < mesh.Cell3DNumberEdges(neigh_3D[n3D]); k++)
                    {
                        if (mesh.Cell1DIsActive(mesh.Cell3DEdge(neigh_3D[n3D], k)))
                            edges_new.push_back(mesh.Cell3DEdge(neigh_3D[n3D], k));
                    }

                    for (unsigned int k = 0; k < mesh.Cell3DNumberFaces(neigh_3D[n3D]); k++)
                    {
                        if (mesh.Cell3DFace(neigh_3D[n3D], k) != id_face)
                            faces_new.push_back(mesh.Cell3DFace(neigh_3D[n3D], k));
                    }

                    mesh.Cell3DAddEdges(neigh_3D[n3D], edges_new);
                    mesh.Cell3DAddVertices(neigh_3D[n3D], vertices_new);
                    mesh.Cell3DAddFaces(neigh_3D[n3D], faces_new);

                    if (level_child - level_cell > data.gap)
                    {
                        num_cells_to_refine++;
                        ids_to_refine.push_back(neigh_3D[n3D]);
                    }
                }
            }
            else
            {
                internal_face_edges[f] = data.cell2Ds[id_face].internal_edges;

                for (unsigned int e = 0; e < 4; e++)
                {
                    std::vector<unsigned int> neigh_2Ds = mesh.Cell1DNeighbourCell2Ds(internal_face_edges[f][e]);
                    cell1D_neigh_2D.insert({internal_face_edges[f][e], {}});
                    for (unsigned int n = 0; n < neigh_2Ds.size(); n++)
                        cell1D_neigh_2D[internal_face_edges[f][e]].insert(neigh_2Ds[n]);

                    if (vertices_belongs_to_face.find(data.cell2Ds[id_face].vertices[e]) != vertices_belongs_to_face.end())
                        vertices_belongs_to_face[data.cell2Ds[id_face].vertices[e]].push_back(data.cell2Ds[id_face].children[e]);
                    else
                        vertices_belongs_to_face.insert({data.cell2Ds[id_face].vertices[e], {data.cell2Ds[id_face].children[e]}});
                }
            }
        }

        std::array<unsigned int, 12> internal_faces;
        std::map<std::array<unsigned int, 2>, unsigned int> barycenters_to_face;
        std::map<unsigned int, std::set<unsigned int>> cell2D_neigh_3D;
        for (unsigned int i = 0; i < 12; i++)
        {
            const unsigned int edge_id = data.cell3Ds[id_to_refine].edges[i];
            const unsigned int level_child = data.cell1Ds[edge_id].level + 1;

            unsigned int count = 0;
            std::array<unsigned int, 2> adiacent_faces;
            std::array<unsigned int, 2> adiacent_faces_edges;
            for (unsigned int f = 0; f < 6; f++)
            {
                for (unsigned int e = 0; e < 4; e++)
                {
                    if (data.cell2Ds[data.cell3Ds[id_to_refine].faces[f]].edges[e] == edge_id)
                    {
                        adiacent_faces[count] = f;
                        adiacent_faces_edges[count] = e;
                        count++;
                    }
                }
            }

            if (count != 2)
                throw std::runtime_error("not valid configuration");

            std::vector<unsigned int> edges = {internal_face_edges[adiacent_faces[0]][adiacent_faces_edges[0]],
                                               internal_edges[adiacent_faces[0]],
                                               internal_edges[adiacent_faces[1]],
                                               internal_face_edges[adiacent_faces[1]][adiacent_faces_edges[1]]};

            cell1D_neigh_2D[internal_face_edges[adiacent_faces[0]][adiacent_faces_edges[0]]].insert(data.cell2Ds.size());
            cell1D_neigh_2D[internal_edges[adiacent_faces[0]]].insert(data.cell2Ds.size());
            cell1D_neigh_2D[internal_edges[adiacent_faces[1]]].insert(data.cell2Ds.size());
            cell1D_neigh_2D[internal_face_edges[adiacent_faces[1]][adiacent_faces_edges[1]]].insert(data.cell2Ds.size());

            std::vector<unsigned int> vertices = {mid_point_id[i],
                                                  barycenter_id[adiacent_faces[0]],
                                                  internal_point_id,
                                                  barycenter_id[adiacent_faces[1]]};

            std::vector<unsigned int> new_vertices;
            std::vector<unsigned int> new_edges;
            {
                std::list<unsigned int> extended_vertices;
                std::list<unsigned int> extended_edges;

                for (unsigned int v = 0; v < 4; v++)
                    extends_cell2Ds(data, mesh, edges[v], vertices[v], extended_vertices, extended_edges);

                new_vertices.resize(extended_vertices.size());
                new_edges.resize(extended_edges.size());

                unsigned int v = 0;
                for (unsigned int v_id : extended_vertices)
                    new_vertices[v++] = v_id;

                unsigned int e = 0;
                for (unsigned int e_id : extended_edges)
                    new_edges[e++] = e_id;
            }

            if (barycenters_to_face.find({barycenter_id[adiacent_faces[0]], barycenter_id[adiacent_faces[1]]}) ==
                    barycenters_to_face.end() &&
                barycenters_to_face.find({barycenter_id[adiacent_faces[1]], barycenter_id[adiacent_faces[0]]}) ==
                    barycenters_to_face.end())
                barycenters_to_face[{barycenter_id[adiacent_faces[0]], barycenter_id[adiacent_faces[1]]}] = i;

            internal_faces[i] = mesh.Cell2DAppend(1);
            mesh.Cell2DAddVertices(internal_faces[i], new_vertices);
            mesh.Cell2DAddEdges(internal_faces[i], new_edges);
            mesh.Cell2DSetState(internal_faces[i], true);
            mesh.Cell2DSetMarker(internal_faces[i], 0);
            cell2D_neigh_3D.insert({internal_faces[i], {}});

            Octatree::Cell2D cell2D;
            cell2D.level = level_child;
            cell2D.cut = false;
            cell2D.father = std::numeric_limits<unsigned int>::max();

            Eigen::MatrixXd coordinates(3, 4);
            for (unsigned int v = 0; v < 4; v++)
                coordinates.col(v) << mesh.Cell0DCoordinates(vertices[v]);

            cell2D.barycenter = geometry_utilities.PolygonBarycenter(coordinates);
            std::copy_n(edges.begin(), 4, cell2D.edges.begin());
            std::copy_n(vertices.begin(), 4, cell2D.vertices.begin());
            data.cell2Ds.push_back(cell2D);
        }

        if (vertices_belongs_to_face.size() != 8)
            throw std::runtime_error("not valid configuration");

        std::vector<std::vector<unsigned int>> cell3D_faces(8);
        std::vector<std::vector<unsigned int>> cell3D_vertices(8);
        std::vector<std::vector<unsigned int>> cell3D_edges(8);
        unsigned int c = 0;
        for (const auto &v : vertices_belongs_to_face)
        {
            std::vector<unsigned int> local_barycenters;

            std::set<unsigned int> cell3D_face;
            std::set<unsigned int> cell3D_vertex;
            std::set<unsigned int> cell3D_edge;

            std::set<unsigned int> cell3D_face_red;
            std::set<unsigned int> cell3D_vertex_red;
            std::set<unsigned int> cell3D_edge_red;

            for (unsigned int i = 0; i < v.second.size(); i++)
            {
                const unsigned int face_id = v.second[i];

                extends_faces_cell3Ds(data, face_id, cell3D_face);

                for (unsigned int j = 0; j < 4; j++)
                    cell3D_vertex_red.insert(data.cell2Ds[face_id].vertices[j]);

                for (unsigned int j = 0; j < 4; j++)
                    cell3D_edge_red.insert(data.cell2Ds[face_id].edges[j]);

                cell3D_face_red.insert(face_id);
                local_barycenters.push_back(data.cell2Ds[face_id].vertices[2]);
            }

            if (local_barycenters.size() != 3)
                throw std::runtime_error("not valid configuration");

            for (unsigned int i = 0; i < 2; i++)
            {
                for (unsigned int j = i + 1; j < 3; j++)
                {
                    unsigned int face_id;

                    if (barycenters_to_face.find({local_barycenters[i], local_barycenters[j]}) != barycenters_to_face.end())
                        face_id = internal_faces[barycenters_to_face[{local_barycenters[i], local_barycenters[j]}]];
                    else if (barycenters_to_face.find({local_barycenters[j], local_barycenters[i]}) !=
                             barycenters_to_face.end())
                        face_id = internal_faces[barycenters_to_face[{local_barycenters[j], local_barycenters[i]}]];
                    else
                        throw std::runtime_error("not valid configuration");

                    for (unsigned int j = 0; j < 4; j++)
                        cell3D_vertex_red.insert(data.cell2Ds[face_id].vertices[j]);

                    for (unsigned int j = 0; j < 4; j++)
                        cell3D_edge_red.insert(data.cell2Ds[face_id].edges[j]);

                    cell3D_face_red.insert(face_id);
                    cell3D_face.insert(face_id);
                    cell2D_neigh_3D[face_id].insert(data.cell3Ds.size());
                }
            }

            for (unsigned int face_id : cell3D_face)
            {
                for (unsigned int j = 0; j < mesh.Cell2DNumberVertices(face_id); j++)
                    cell3D_vertex.insert(mesh.Cell2DVertex(face_id, j));

                for (unsigned int j = 0; j < mesh.Cell2DNumberEdges(face_id); j++)
                    cell3D_edge.insert(mesh.Cell2DEdge(face_id, j));
            }

            cell3D_faces[c].resize(cell3D_face.size());
            cell3D_vertices[c].resize(cell3D_vertex.size());
            cell3D_edges[c].resize(cell3D_edge.size());

            unsigned int i = 0;
            for (const auto val : cell3D_face)
                cell3D_faces[c][i++] = val;

            i = 0;
            for (const auto val : cell3D_vertex)
                cell3D_vertices[c][i++] = val;

            i = 0;
            for (const auto val : cell3D_edge)
                cell3D_edges[c][i++] = val;

            c++;

            Octatree::Cell3D cell3d;

            i = 0;
            for (const auto val : cell3D_face_red)
                cell3d.faces[i++] = val;

            i = 0;
            Eigen::MatrixXd coordinates = Eigen::MatrixXd::Zero(3, 8);
            for (const auto val : cell3D_vertex_red)
            {
                cell3d.vertices[i] = val;
                coordinates.col(i) = mesh.Cell0DCoordinates(val);
                i++;
            }
            cell3d.barycenter = geometry_utilities.PolyhedronBarycenter(coordinates);

            i = 0;
            for (const auto val : cell3D_edge_red)
                cell3d.edges[i++] = val;

            data.cell3Ds.push_back(cell3d);
        }

        const std::vector<unsigned int> newCells2DId =
            Gedim::MeshUtilities::SplitCell3D(id_to_refine, cell3D_vertices, cell3D_edges, cell3D_faces, mesh);
        mesh.Cell3DSetState(id_to_refine, false);
        std::copy_n(newCells2DId.begin(), 8, data.cell3Ds[id_to_refine].sub_cells.begin());

        for (const auto &c : cell1D_neigh_2D)
        {
            mesh.Cell1DInitializeNeighbourCell2Ds(c.first, c.second.size());
            unsigned int i = 0;
            for (const auto s : c.second)
            {
                mesh.Cell1DInsertNeighbourCell2D(c.first, i, s);
                i++;
            }
        }

        for (const auto &c : cell2D_neigh_3D)
        {
            mesh.Cell2DInitializeNeighbourCell3Ds(c.first, c.second.size());
            unsigned int i = 0;
            for (const auto s : c.second)
            {
                mesh.Cell2DInsertNeighbourCell3D(c.first, i, s);
                i++;
            }
        }
    }
}
// ***************************************************************************
} // namespace OctatreeUtilities
} // namespace Gedim
