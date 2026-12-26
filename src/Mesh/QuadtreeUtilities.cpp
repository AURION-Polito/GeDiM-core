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

#include "QuadtreeUtilities.hpp"

#include "MeshUtilities.hpp"

namespace Gedim
{
namespace QuadtreeUtilities
{
// ***************************************************************************
void initialize_data(const Gedim::GeometryUtilities geometry_utilities,
                     const Gedim::MeshMatricesDAO &mesh,
                     Gedim::QuadtreeUtilities::Quadtree &data,
                     const unsigned int &gap)
{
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
    }
}
// ***************************************************************************
void extends(const Gedim::QuadtreeUtilities::Quadtree &data,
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
        extends(data, mesh, data.cell1Ds[root_edge].children[0], root_vertex, extended_vertices, extended_edges);

        if (root_vertex == mesh.Cell1DOrigin(data.cell1Ds[root_edge].children[0]))
            extends(data, mesh, data.cell1Ds[root_edge].children[1], mesh.Cell1DEnd(data.cell1Ds[root_edge].children[0]), extended_vertices, extended_edges);
        else
            extends(data, mesh, data.cell1Ds[root_edge].children[1], mesh.Cell1DOrigin(data.cell1Ds[root_edge].children[0]), extended_vertices, extended_edges);
    }
    else
    {
        extends(data, mesh, data.cell1Ds[root_edge].children[1], root_vertex, extended_vertices, extended_edges);

        if (root_vertex == mesh.Cell1DOrigin(data.cell1Ds[root_edge].children[1]))
            extends(data, mesh, data.cell1Ds[root_edge].children[0], mesh.Cell1DEnd(data.cell1Ds[root_edge].children[1]), extended_vertices, extended_edges);
        else
            extends(data, mesh, data.cell1Ds[root_edge].children[0], mesh.Cell1DOrigin(data.cell1Ds[root_edge].children[1]), extended_vertices, extended_edges);
    }
}
// ***************************************************************************
void quadtree_refinement(const Gedim::GeometryUtilities geometry_utilities,
                         std::vector<unsigned int> &ids_to_refine,
                         Gedim::MeshMatrices &mesh_data,
                         Gedim::MeshMatricesDAO &mesh,
                         Gedim::QuadtreeUtilities::Quadtree &data)
{
    unsigned int num_cells_to_refine = ids_to_refine.size();
    for (unsigned int cell_id = 0; cell_id < num_cells_to_refine; cell_id++)
    {
        const unsigned int id_to_refine = ids_to_refine[cell_id];
        if (!mesh.Cell2DIsActive(id_to_refine))
            continue;

        const unsigned int internal_point_id = mesh.Cell0DAppend(1);
        mesh.Cell0DSetState(internal_point_id, true);
        mesh.Cell0DInsertCoordinates(internal_point_id, data.cell2Ds[id_to_refine].barycenter);
        mesh.Cell0DSetMarker(internal_point_id, 0);

        std::array<unsigned int, 4> mid_point_id;
        std::array<std::array<unsigned int, 2>, 4> sub_edges;
        std::array<unsigned int, 4> internal_edges;

        for (unsigned int i = 0; i < 4; i++)
        {
            const unsigned int edge_id = data.cell2Ds[id_to_refine].edges[i];
            const unsigned int level_child = data.cell1Ds[edge_id].level + 1;

            const unsigned int origin_id = data.cell2Ds[id_to_refine].vertices[i];
            const unsigned int end_id = data.cell2Ds[id_to_refine].vertices[(i + 1) % 4];

            if (!data.cell1Ds[edge_id].cut)
            {
                const unsigned int marker_edge = mesh.Cell1DMarker(edge_id);
                const unsigned int numCell1DNumberNeighbourCell2D = mesh.Cell1DNumberNeighbourCell2D(edge_id);

                const Eigen::Vector3d origin_edge = mesh.Cell0DCoordinates(origin_id);
                const Eigen::Vector3d end_edge = mesh.Cell0DCoordinates(end_id);
                const Eigen::Vector3d mid_point = origin_edge + 0.5 * (end_edge - origin_edge);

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

                for (unsigned int n = 0; n < numCell1DNumberNeighbourCell2D; n++)
                {
                    if (!mesh.Cell1DHasNeighbourCell2D(edge_id, n))
                        continue;

                    const unsigned int neigh_id = mesh.Cell1DNeighbourCell2D(edge_id, n);
                    mesh.Cell1DInsertNeighbourCell2D(sub_edges[i][0], n, neigh_id);
                    mesh.Cell1DInsertNeighbourCell2D(sub_edges[i][1], n, neigh_id);

                    if (neigh_id == id_to_refine)
                        continue;

                    const unsigned int local_edge_id = mesh.Cell2DFindEdge(neigh_id, edge_id);

                    unsigned int father_id = mesh.Cell2DEdge(neigh_id, local_edge_id);
                    unsigned int level_cell = data.cell1Ds[father_id].level;

                    while (father_id != data.cell2Ds[neigh_id].edges[0] && father_id != data.cell2Ds[neigh_id].edges[1] &&
                           father_id != data.cell2Ds[neigh_id].edges[2] && father_id != data.cell2Ds[neigh_id].edges[3])
                    {
                        father_id = data.cell1Ds[father_id].father;
                        level_cell = data.cell1Ds[father_id].level;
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

                    if (level_child - level_cell > data.gap)
                    {
                        num_cells_to_refine++;
                        ids_to_refine.push_back(neigh_id);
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

            internal_edges[i] = mesh.Cell1DAppend(1);
            mesh.Cell1DInsertExtremes(internal_edges[i], mid_point_id[i], internal_point_id);
            mesh.Cell1DSetState(internal_edges[i], true);
            mesh.Cell1DSetMarker(internal_edges[i], 0);
            data.cell1Ds.push_back({level_child,
                                    std::numeric_limits<unsigned int>::max(),
                                    false,
                                    {std::numeric_limits<unsigned int>::max(), std::numeric_limits<unsigned int>::max()}});
        }

        std::array<Gedim::QuadtreeUtilities::Quadtree::Cell2D, 4> newCell2Ds;
        {
            newCell2Ds[0].vertices = {data.cell2Ds[id_to_refine].vertices[0], mid_point_id[0], internal_point_id, mid_point_id[3]};
            newCell2Ds[0].edges = {sub_edges[0][0], internal_edges[0], internal_edges[3], sub_edges[3][1]};

            Eigen::MatrixXd coordinates(3, 4);
            for (unsigned int v = 0; v < 4; v++)
                coordinates.col(v) << mesh.Cell0DCoordinates(newCell2Ds[0].vertices[v]);

            newCell2Ds[0].barycenter = geometry_utilities.PolygonBarycenter(coordinates);
            data.cell2Ds.push_back(newCell2Ds[0]);
        }

        {
            newCell2Ds[1].vertices = {mid_point_id[0], data.cell2Ds[id_to_refine].vertices[1], mid_point_id[1], internal_point_id};
            newCell2Ds[1].edges = {sub_edges[0][1], sub_edges[1][0], internal_edges[1], internal_edges[0]};

            Eigen::MatrixXd coordinates(3, 4);
            for (unsigned int v = 0; v < 4; v++)
                coordinates.col(v) << mesh.Cell0DCoordinates(newCell2Ds[1].vertices[v]);

            newCell2Ds[1].barycenter = geometry_utilities.PolygonBarycenter(coordinates);

            data.cell2Ds.push_back(newCell2Ds[1]);
        }

        {
            newCell2Ds[2].vertices = {internal_point_id, mid_point_id[1], data.cell2Ds[id_to_refine].vertices[2], mid_point_id[2]};
            newCell2Ds[2].edges = {internal_edges[1], sub_edges[1][1], sub_edges[2][0], internal_edges[2]};

            Eigen::MatrixXd coordinates(3, 4);
            for (unsigned int v = 0; v < 4; v++)
                coordinates.col(v) << mesh.Cell0DCoordinates(newCell2Ds[2].vertices[v]);

            newCell2Ds[2].barycenter = geometry_utilities.PolygonBarycenter(coordinates);

            data.cell2Ds.push_back(newCell2Ds[2]);
        }

        {
            newCell2Ds[3].vertices = {mid_point_id[3], internal_point_id, mid_point_id[2], data.cell2Ds[id_to_refine].vertices[3]};
            newCell2Ds[3].edges = {internal_edges[3], internal_edges[2], sub_edges[2][1], sub_edges[3][0]};

            Eigen::MatrixXd coordinates(3, 4);
            for (unsigned int v = 0; v < 4; v++)
                coordinates.col(v) << mesh.Cell0DCoordinates(newCell2Ds[3].vertices[v]);

            newCell2Ds[3].barycenter = geometry_utilities.PolygonBarycenter(coordinates);

            data.cell2Ds.push_back(newCell2Ds[3]);
        }

        std::vector<Eigen::MatrixXi> subCells2D(4);
        for (unsigned int i = 0; i < 4; i++)
        {
            std::list<unsigned int> extended_vertices;
            std::list<unsigned int> extended_edges;

            for (unsigned int v = 0; v < 4; v++)
                extends(data, mesh, newCell2Ds[i].edges[v], newCell2Ds[i].vertices[v], extended_vertices, extended_edges);

            subCells2D[i] = Eigen::MatrixXi::Zero(2, extended_vertices.size());

            unsigned int v = 0;
            for (unsigned int v_id : extended_vertices)
                subCells2D[i](0, v++) = v_id;

            unsigned int e = 0;
            for (unsigned int e_id : extended_edges)
                subCells2D[i](1, e++) = e_id;
        }

        const std::vector<unsigned int> newCells2DId = Gedim::MeshUtilities::SplitCell2D(id_to_refine, subCells2D, mesh);

        {
            mesh.Cell1DInitializeNeighbourCell2Ds(internal_edges[0], 2);
            mesh.Cell1DInsertNeighbourCell2D(internal_edges[0], 0, newCells2DId[0]);
            mesh.Cell1DInsertNeighbourCell2D(internal_edges[0], 1, newCells2DId[1]);

            mesh.Cell1DInitializeNeighbourCell2Ds(internal_edges[1], 2);
            mesh.Cell1DInsertNeighbourCell2D(internal_edges[1], 0, newCells2DId[1]);
            mesh.Cell1DInsertNeighbourCell2D(internal_edges[1], 1, newCells2DId[2]);

            mesh.Cell1DInitializeNeighbourCell2Ds(internal_edges[2], 2);
            mesh.Cell1DInsertNeighbourCell2D(internal_edges[2], 0, newCells2DId[2]);
            mesh.Cell1DInsertNeighbourCell2D(internal_edges[2], 1, newCells2DId[3]);

            mesh.Cell1DInitializeNeighbourCell2Ds(internal_edges[3], 2);
            mesh.Cell1DInsertNeighbourCell2D(internal_edges[3], 0, newCells2DId[0]);
            mesh.Cell1DInsertNeighbourCell2D(internal_edges[3], 1, newCells2DId[3]);
        }
    }
}
// ***************************************************************************
} // namespace QuadtreeUtilities
} // namespace Gedim
