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

#ifndef __OctatreeUtilities_H
#define __OctatreeUtilities_H

#include "GeometryUtilities.hpp"
#include "IMeshDAO.hpp"
#include <vector>

namespace Gedim
{
namespace OctatreeUtilities
{

struct Octatree
{
    struct Cell3D
    {
        std::array<unsigned int, 12> edges;
        std::array<unsigned int, 8> vertices;
        std::array<unsigned int, 6> faces;

        Eigen::Vector3d barycenter;

        std::array<unsigned int, 8> sub_cells;
    };

    struct Cell2D
    {
        unsigned int level = 0;
        unsigned int father = std::numeric_limits<unsigned int>::max();
        bool cut = false;
        std::array<unsigned int, 4> edges;
        std::array<unsigned int, 4> vertices;
        Eigen::Vector3d barycenter;
        std::array<unsigned int, 4> children;
        std::array<unsigned int, 4> internal_edges;
        unsigned int barycenter_id = std::numeric_limits<unsigned int>::max();
    };

    struct Cell1D
    {
        unsigned int level = 0;
        unsigned int father = std::numeric_limits<unsigned int>::max();
        bool cut = false;
        std::array<unsigned int, 2> children;
        unsigned int mid_point_id = std::numeric_limits<unsigned int>::max();
    };

    std::vector<Cell3D> cell3Ds;
    std::vector<Cell2D> cell2Ds;
    std::vector<Cell1D> cell1Ds;

    unsigned int gap = std::numeric_limits<unsigned int>::max();
};

void initialize_data(const Gedim::GeometryUtilities geometry_utilities,
                     const Gedim::MeshMatricesDAO &mesh,
                     Gedim::OctatreeUtilities::Octatree &data,
                     const unsigned int &gap = std::numeric_limits<unsigned int>::max());

void octatree_refinement(const Gedim::GeometryUtilities geometry_utilities,
                         std::vector<unsigned int> &ids_to_refine,
                         Gedim::MeshMatrices &mesh_data,
                         Gedim::MeshMatricesDAO &mesh,
                         Gedim::OctatreeUtilities::Octatree &data);

} // namespace OctatreeUtilities
} // namespace Gedim

#endif
