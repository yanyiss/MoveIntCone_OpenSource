#include "pipeline.h"
#include <vector>
#include <unordered_set>
#include <unordered_map>
#include <random>
//#include <windows.h>
#include <chrono>
#include <thread>
#define ENSURE_DISTORSION_DECREASE_WHEN_MOVING_CONES 1
#define COULD_MOVE_TO_CONES 0
#define pipeline_data 0
#define code_for_ablation_study_of_reducing_frequency 0
#define code_for_different_h_test 0
namespace MoveIntCones
{
    bool ConeManager::if_remove_repeatedly(int coneId)
    {
        return false;
        if (remove_flag[coneId])
        {
            return true;
        }
        else
        {
            remove_flag[coneId] = 1;
            return false;
        }
    }

    int AddConeHelper::recommend_addConeNum()
    {
        //return 2;
        double current_distortion = info.back().current_distortion;
        int coneListNum = info.back().coneListNum;
        if (current_distortion > 3.0 * target_distortion)
        {
            return std::min(gurobi_MaxVarNum,
                2 * int(current_distortion / target_distortion) * std::max(1, int(coneListNum / gurobi_MaxVarNum)));
        }
        else if (current_distortion > 1.5 * target_distortion)
        {
            if (coneListNum > gurobi_MaxVarNum * 2)
            {
                return 4;
            }
            else
            {
                return 2;
            }
        }
        else
        {
            if (coneListNum > gurobi_MaxVarNum * 2)
            {
                return 2;
            }
            else
            {
                return 1;
            }
        }
    }

    void ZeroEnergyCof::initialize(cholmod_factor* laplacian_factor_, cholmod_common* cm_, 
        cholmod_dense* gauss_, cholmod_dense* area_, int varN_, int special_v_, timeRecorder& tr_)
    {
        laplacian_factor = laplacian_factor_;
        cm = cm_;
        varN = varN_;
        special_v = special_v_;
        if (special_v == -1)
        {
            has_boundary = true;
        }
        else
        {
            has_boundary = false;
        }
        tr = &tr_;
        solution_collection.assign(varN, nullptr);

        auto gauss = cholmod_copy_dense(gauss_, cm);
        double* gaussx = (double*)gauss->x;
        double* areax = (double*)area_->x;
        area.resize(varN);
        for (int i = 0; i < varN; ++i)
        {
            area(i) = areax[i];
        }
        if (!has_boundary)
        {
            gaussx[special_v] = 0;
        }
        //origin_alpha
        auto cholmod_alpha = cholmod_solve(CHOLMOD_A, laplacian_factor, gauss, cm);
        origin_alpha.resize(varN);
        double* cholmod_alphax = (double*)cholmod_alpha->x;
        for (int i = 0; i < varN; ++i)
        {
            origin_alpha(i) = cholmod_alphax[i];
        }

        typedef std::vector<Eigen::Triplet<double>> vectri;
        vectri trip; trip.reserve(varN);
        for (int i = 0; i < varN; ++i)
        {
            trip.emplace_back(i, i, area(i));
        }
        A.resize(varN, varN);
        A.setFromTriplets(trip.begin(), trip.end());
        I.resize(varN);
        I.setConstant(1.0);

        cholmod_free_dense(&gauss, cm);
        cholmod_free_dense(&cholmod_alpha, cm);
    }

    void ZeroEnergyCof::solve_unit(std::vector<int>& ids)
    {
        for (int i = 0; i < ids.size(); ++i)
        {
            int id = ids[i];
            auto& sc = solution_collection[id];
            if (sc)
                continue;
            if (id == special_v)
            {
                sc = cholmod_zeros(varN, 1, CHOLMOD_REAL, cm);
            }
            else
            {
                sc = cholmod_zeros(varN, 1, CHOLMOD_REAL, cm);
                auto scx = (double*)sc->x;
                scx[id] = 1.0;
                sc = cholmod_solve(CHOLMOD_A, laplacian_factor, sc, cm);
            }
        }
    }

    void ZeroEnergyCof::update(std::vector<int>& fixed, std::vector<int>& variable, std::vector<int>& integers) 
    {
        tr->begin("updateCof");
        solve_unit(fixed);
        solve_unit(variable);
        //timeFunc.begin("setVm");
        alpha = origin_alpha;
        for (int i = 0; i < fixed.size(); ++i)
        {
            auto scix = (double*)solution_collection[fixed[i]]->x;
            for (int j = 0; j < varN; ++j)
            {
                alpha(j) -= M_PI_2 * integers[fixed[i]] * scix[j];
            }
        }
        int m = variable.size();
        beta.resize(varN, m);
        for (int i = 0; i < m; ++i)
        {
            auto scix = (double*)solution_collection[variable[i]]->x;
            for (int j = 0; j < varN; ++j)
            {
                beta(j, i) = -M_PI_2 * scix[j];
            }
        }
        constCof = alpha.dot(A * alpha);
        kCof = beta.transpose() * (A * alpha) * 2.0;
        cCof = I.dot(A * alpha) * 2.0;
        cCofk = I.transpose() * (A * beta) * 2.0;
        kCofk = beta.transpose() * (A * beta);
        cCofc = 1.0;
        tr->end("updateCof");
    }
    
    void ZeroEnergyCof::update(std::vector<int>& all, std::vector<int>& integers, VectorXi& seamIntegers)
    {
        tr->begin("updateCof");
        auto righthand1 = cholmod_zeros(varN, 1, CHOLMOD_REAL, cm);
        auto righthandx = (double*)righthand1->x;
        for (int i = 0; i < all.size(); ++i)
        {
            righthandx[all[i]] = -integers[all[i]] * M_PI_2;
        }

        auto righthand2 = cholmod_solve(CHOLMOD_A, laplacian_factor, righthand1, cm);
        righthandx = (double*)righthand2->x;
        alpha.resize(varN);
        for (int i = 0; i < varN; ++i)
        {
            alpha(i) = origin_alpha(i) + righthandx[i];
        }

        constCof = alpha.dot(A * alpha);
        cCof = I.dot(A * alpha) * 2.0;
        cCofc = 1.0;
        cholmod_free_dense(&righthand1, cm);
        cholmod_free_dense(&righthand2, cm);
        tr->end("updateCof");
    }

    double ZeroEnergyCof::calcEnergy(double& free_c, VectorXd& h)
    {
        tr->begin("calcDistortion");
        free_c = has_boundary ? 0 : -cCof / (2.0 * cCofc);
        return sqrt(free_c * cCofc * free_c + cCof * free_c + constCof);
        tr->end("calcDistortion");
    }

    void IntConesMover::new_add_cone_method()
    {
        cone_num = coneList.size();
        int add_num = ach.recommend_addConeNum();
        int add_count = 0;
        // -1: not visited,
        // 0 : visited,
        // 1 : visited unsigned,
        // 2 : visited unsigned revisited 
        std::vector<int> visit_status(vN, -1);
        std::vector<bool> filter_status(vN, false);
        max_list.clear();
        visit_status[0] = 1;
        std::deque<int> v_q;
        v_q.push_back(0);
        int list_pos = -1;
        double filter_ratio = current_distortion;
        // if u.max < filter_ratio or u.min > -filter_ratio
        // filter_ratio needs to be updated


        if (fabs(u[0]) > filter_ratio)
        {
            filter_status[0] = true;
            double max_temp_u = fabs(u[0]);
            if (coneStatus[0] == 0 || mesh.is_boundary(mesh.vertex_handle(0))) max_temp_u = 0;
            //max_id, max_u, range_size, cone_num, v_list, cone_list, sign
            GraphList temp(0, max_temp_u, u[0] * u[0] * vector_area[0], 0, {}, {}, (u[0] > 0));
            max_list.push_back(temp);
            list_pos++;
            if (1 - coneStatus[0])
            {
                max_list[list_pos].cone_num++;
                max_list[list_pos].cone_list.push_back(0);
            }
            max_list[list_pos].v_list.push_back(0);
        }
        else
        {
            filter_status[0] = false;
        }
        while (!v_q.empty())
        {
            int front = v_q.front();
            v_q.pop_front();

            if (visit_status[front] == 2)
            {
                double max_temp_u = fabs(u[front]);
                if (coneStatus[front] == 0) max_temp_u = 0;
                GraphList temp(front, max_temp_u, u[front] * u[front] * vector_area[front], 0, {}, {}, (u[front] > 0));
                max_list.push_back(temp);
                list_pos++;
                if (1 - coneStatus[front])
                {
                    max_list[list_pos].cone_num++;
                    max_list[list_pos].cone_list.push_back(front);
                }
                max_list[list_pos].v_list.push_back(front);
                visit_status[front] = 1;
            }
            for (auto vv : mesh.vv_range(mesh.vertex_handle(front)))
            {
                if (visit_status[vv.idx()] < 0)
                {
                    if (fabs(u[vv.idx()]) > filter_ratio)
                    {
                        if (!filter_status[front])
                        {
                            filter_status[vv.idx()] = true;
                            v_q.push_front(vv.idx());
                            double max_temp_u = fabs(u[vv.idx()]);
                            if (coneStatus[vv.idx()] == 0 || mesh.is_boundary(vv)) max_temp_u = 0;
                            GraphList temp(vv.idx(), max_temp_u, u[vv.idx()] * u[vv.idx()] * vector_area[vv.idx()], 0, {}, {}, (u[vv.idx()] > 0));
                            max_list.push_back(temp);
                            list_pos++;
                            if (1 - coneStatus[vv.idx()])
                            {
                                max_list[list_pos].cone_num++;
                                max_list[list_pos].cone_list.push_back(vv.idx());
                            }
                            max_list[list_pos].v_list.push_back(vv.idx());
                            visit_status[vv.idx()] = 1;
                            break;
                        }
                        else if ((u[vv.idx()] > 0) == max_list[list_pos].sign)
                        {
                            filter_status[vv.idx()] = true;
                            v_q.push_front(vv.idx());
                            max_list[list_pos].range_size += u[vv.idx()] * u[vv.idx()] * vector_area[vv.idx()];
                            //max_list[list_pos].range_size += 1;
                            if (fabs(u[vv.idx()]) > max_list[list_pos].max_u && coneStatus[vv.idx()] == 1 && (!mesh.is_boundary(vv)))
                            {
                                max_list[list_pos].max_u = fabs(u[vv.idx()]);
                                max_list[list_pos].max_id = vv.idx();
                            }
                            if (1 - coneStatus[vv.idx()])
                            {
                                max_list[list_pos].cone_num++;
                                max_list[list_pos].cone_list.push_back(vv.idx());
                            }
                            max_list[list_pos].v_list.push_back(vv.idx());
                            visit_status[vv.idx()] = 1;
                        }
                        else
                        {
                            filter_status[vv.idx()] = true;
                            visit_status[vv.idx()] = 2;
                            v_q.push_back(vv.idx());
                        }
                    }
                    else
                    {
                        v_q.push_back(vv.idx());
                        visit_status[vv.idx()] = 1;
                    }
                }
                else if (visit_status[vv.idx()] == 2)
                {
                    if (!filter_status[front])
                    {
                        filter_status[vv.idx()] = true;
                        v_q.push_front(vv.idx());
                        double max_temp_u = fabs(u[vv.idx()]);
                        if (coneStatus[vv.idx()] == 0 || mesh.is_boundary(vv)) max_temp_u = 0;
                        GraphList temp(vv.idx(), max_temp_u, u[vv.idx()] * u[vv.idx()] * vector_area[vv.idx()], 0, {}, {}, (u[vv.idx()] > 0));
                        max_list.push_back(temp);
                        list_pos++;
                        if (1 - coneStatus[vv.idx()])
                        {
                            max_list[list_pos].cone_num++;
                            max_list[list_pos].cone_list.push_back(vv.idx());
                        }
                        max_list[list_pos].v_list.push_back(vv.idx());
                        visit_status[vv.idx()] = 1;
                        break;
                    }
                    if ((u[vv.idx()] > 0) == max_list[list_pos].sign)
                    {
                        filter_status[vv.idx()] = true;
                        v_q.push_front(vv.idx());
                        max_list[list_pos].range_size += u[vv.idx()] * u[vv.idx()] * vector_area[vv.idx()];
                        //max_list[list_pos].range_size += 1;
                        if (fabs(u[vv.idx()]) > max_list[list_pos].max_u && coneStatus[vv.idx()] == 1 && (!mesh.is_boundary(vv)))
                        {
                            max_list[list_pos].max_u = fabs(u[vv.idx()]);
                            max_list[list_pos].max_id = vv.idx();
                        }
                        if (1 - coneStatus[vv.idx()])
                        {
                            max_list[list_pos].cone_num++;
                            max_list[list_pos].cone_list.push_back(vv.idx());
                        }
                        max_list[list_pos].v_list.push_back(vv.idx());
                        visit_status[vv.idx()] = 1;
                    }
                }
            }
        }


        int positive_num = 0, negative_num = 0;
        std::vector<int> sort_id;
        for (int i = 0; i < max_list.size(); i++)
        {
            sort_id.push_back(i);
        }
        std::sort(sort_id.begin(), sort_id.end(), [&](const auto& v1_idx, const auto& v2_idx) {
            return max_list[v1_idx].range_size / (max_list[v1_idx].cone_num + 1) 
                   > max_list[v2_idx].range_size / (max_list[v2_idx].cone_num + 1);
            //return max_list[v1_idx].range_size  > max_list[v2_idx].range_size ;
            });

        std::vector<int> update_list;
        std::vector<int> add_flag(vN, 0);

        auto add_operation = [&](GraphList& ml)
            {
                if (positive_num + negative_num >= add_num)
                    return;
                if (ml.sign && positive_num < (add_num + 1) / 2)
                {
                    update_list.push_back(ml.max_id);
                    add_flag[ml.max_id] = 1;
                    ++positive_num;
                }
                else if (!ml.sign && negative_num < (add_num + 1) / 2)
                {
                    update_list.push_back(ml.max_id);
                    add_flag[ml.max_id] = 1;
                    ++negative_num;
                }
            };

        auto check_2_neighbor = [&](int id)
            {
                for (auto v : mesh.vv_range(mesh.vertex_handle(id)))
                {
                    if (coneStatus[id] == 0)
                        return false;
                    for (auto vv : mesh.vv_range(v))
                    {
                        if (coneStatus[id] == 0)
                            return false;
                    }
                }
                return true;
            };
        for (size_t i = 0; i < max_list.size(); ++i)
        {
            auto& ml = max_list[sort_id[i]];
            if (ml.cone_num < 2 && !is_restricted(ml.max_id) && coneStatus[ml.max_id] == 1 && check_2_neighbor(ml.max_id))
            {
                add_operation(ml);
            }
        }
        for (size_t i = 0; i < max_list.size(); ++i)
        {
            auto& ml = max_list[sort_id[i]];
            if (!is_restricted(ml.max_id) && coneStatus[ml.max_id] == 1 && add_flag[ml.max_id] == 0)
            {
                add_operation(ml);
            }
        }
        if (update_list.size() == 0)
        {

        }
        //dprint("ul size:", update_list.size());
        int prev_cone_num = coneList.size();
        for (auto ul : update_list)
        {
            coneStatus[ul] = 0;
            coneList.push_back(ul);
            coneInteger[ul] = 0;
        }
        info_list.emplace_back(info_list.size(), timeFunc.timeMark["total"].second,
            current_iteration_times, current_distortion, coneList.size() - prev_cone_num, add_num);
    }

    int IntConesMover::add_cone_num()
    {
        int add_num = 0;
        /*if (coneList.size() < gurobi_MaxVarNum)
        {
            return 1;
        }*/
        int aggressive_level = 0;
        if (initial_distortion > 2.0)
        {
            ++aggressive_level;
        }
        if (target_distortion < 0.15)
        {
            ++aggressive_level;
        }

        if (target_distortion <0)
        {
            if (current_distortion > 3.0 * target_distortion)
            {
                add_num = std::min(gurobi_MaxVarNum,
                    2 * int(current_distortion / target_distortion) * std::max(1, int(coneList.size() / gurobi_MaxVarNum)));
            }
            else if (current_distortion > 1.5 * target_distortion)
            {
                if (coneList.size() > gurobi_MaxVarNum * 2)
                {
                    add_num = 4;
                }
                else
                {
                    add_num = 2;
                }
            }
            else
            {
                if (coneList.size() > gurobi_MaxVarNum * 2)
                {
                    add_num = 2;
                }
                else
                {
                    add_num = 1;
                }
            }
        }
        else
        {
            if (current_distortion < 0.25)
            {
                add_num = 1;
            }
            else if (current_distortion < 0.3)
            {
                add_num = 2;
            }
            else if (current_distortion < 0.4)
            {
                add_num = 3;
            }
            else if (current_distortion < 0.5)
            {
                add_num = 5;
            }
            else if (current_distortion < 0.7)
            {
                add_num = 7;
            }
            else if (current_distortion < 1)
            {
                add_num = 10;
            }
            else if (current_distortion < 2)
            {
                add_num = 20;
            }
            else
            {
                add_num = gurobi_MaxVarNum;
            }
            if (non_zero_cones() < gurobi_MaxVarNum)
            {
                add_num = 1;
            }
            if (target_distortion < 1e-3)
            {
                add_num = 10;
            }
        }
        return add_num;
    }

    void IntConesMover::addCones(bool isinit)
    {
        timeFunc.begin("addCones");
        ++add_cone_iteration_times;
        if (!isinit)
        {
            //remove_zero_cones(false);
        }
        int prev_cone_num = coneList.size();
        updateStat = updateStatus::adding;
        ach.emplace_back_info(current_distortion, coneList.size());
        if (isinit)
        {
            int addNum = std::max(initConesNum,
                int(std::ceil(std::fabs(ksum) * 1.0 / (std::min(std::abs(integer_bound.first), std::abs(integer_bound.second))))));
            //addNum = 10;
            if (initial_cone_method == 0)
            {

                curvature_rank_id.resize(vN);
                for (int i = 0; i < vN; ++i)
                {
                    curvature_rank_id[i] = i;
                }

                std::sort(curvature_rank_id.begin(), curvature_rank_id.end(), [&](const auto& v1_idx, const auto& v2_idx) {
                    return fabs(vector_gauss_curvature[v1_idx]) > fabs(vector_gauss_curvature[v2_idx]);
                    });

                int newConeNum = 0;
                for (int i = 0; i < vN; ++i)
                {
                    OpenMesh::VertexHandle vh = mesh.vertex_handle(curvature_rank_id[i]);
                    if (coneStatus[vh.idx()] != 1)
                        continue;
                    if (!mesh.is_boundary(vh))
                    {
                        for (auto vv : mesh.vv_range(vh))
                        {
                            for (auto vvv : mesh.vv_range(vv))
                            {
                                for (auto vvvv : mesh.vv_range(vvv))
                                {
                                    for (auto vvvvv : mesh.vv_range(vvvv))
                                    {
                                        if (coneStatus[vvvvv.idx()] != 1)
                                        {
                                            goto several_for;
                                        }
                                    }
                                }
                            }
                        }
                        //if (curvature_rank_id[i] != 0)
                        if (!is_restricted(curvature_rank_id[i]) && coneStatus[curvature_rank_id[i]] == 1)
                        {
                            coneStatus[curvature_rank_id[i]] = 0;
                            coneList.push_back(curvature_rank_id[i]);
                            coneInteger[curvature_rank_id[i]] = 0;
                            ++newConeNum;
                        }
                    several_for:;
                    }
                    if (newConeNum >= addNum)
                        break;
                }
            }
            else if (initial_cone_method == 1)
            {
                auto ordered_curvature = vector_gauss_curvature;
                std::transform(ordered_curvature.begin(), ordered_curvature.end(),
                    ordered_curvature.begin(), [](double x) {return std::fabs(x); });
                std::sort(ordered_curvature.begin(), ordered_curvature.end(), std::greater<double>());
                double threshold = ordered_curvature[std::floor(vN * 0.5)];



                int add_count = 0;
                // -1: not visited,
                // 0 : visited,
                // 1 : visited unsigned,
                // 2 : visited unsigned revisited 
                std::vector<int> visit_status(vN, -1);
                std::vector<bool> filter_status(vN, false);
                max_list.clear();
                visit_status[0] = 1;
                std::deque<int> v_q;
                v_q.push_back(0);
                int list_pos = -1;
                double filter_ratio = threshold;

                if (fabs(vector_gauss_curvature[0]) > filter_ratio)
                {
                    filter_status[0] = true;
                    double max_temp_curvature = fabs(vector_gauss_curvature[0]);
                    if (coneStatus[0] == 0 || mesh.is_boundary(mesh.vertex_handle(0))) max_temp_curvature = 0;

                    //max_id, max_u, range_size, cone_num, v_list, cone_list, sign
                    GraphList temp(0, max_temp_curvature, std::fabs(vector_gauss_curvature[0]), 0, {}, {}, (vector_gauss_curvature[0] > 0));
                    max_list.push_back(temp);
                    list_pos++;
                    if (1 - coneStatus[0])
                    {
                        max_list[list_pos].cone_num++;
                        max_list[list_pos].cone_list.push_back(0);
                    }
                    max_list[list_pos].v_list.push_back(0);
                }
                else
                {
                    filter_status[0] = false;
                }
                while (!v_q.empty())
                {
                    int front = v_q.front();
                    v_q.pop_front();

                    if (visit_status[front] == 2)
                    {
                        double max_temp_u = fabs(vector_gauss_curvature[front]);
                        if (coneStatus[front] == 0) max_temp_u = 0;
                        GraphList temp(front, max_temp_u, std::fabs(vector_gauss_curvature[front]), 0, {}, {}, (vector_gauss_curvature[front] > 0));
                        max_list.push_back(temp);
                        list_pos++;
                        if (1 - coneStatus[front])
                        {
                            max_list[list_pos].cone_num++;
                            max_list[list_pos].cone_list.push_back(front);
                        }
                        max_list[list_pos].v_list.push_back(front);
                        visit_status[front] = 1;
                    }
                    for (auto vv : mesh.vv_range(mesh.vertex_handle(front)))
                    {
                        if (visit_status[vv.idx()] < 0)
                        {
                            if (fabs(vector_gauss_curvature[vv.idx()]) > filter_ratio)
                            {
                                if (!filter_status[front])
                                {
                                    filter_status[vv.idx()] = true;
                                    v_q.push_front(vv.idx());
                                    double max_temp_u = fabs(vector_gauss_curvature[vv.idx()]);
                                    if (coneStatus[vv.idx()] == 0 || mesh.is_boundary(vv)) max_temp_u = 0;
                                    GraphList temp(vv.idx(), max_temp_u, std::fabs(vector_gauss_curvature[vv.idx()]), 0, {}, {}, (vector_gauss_curvature[vv.idx()] > 0));
                                    max_list.push_back(temp);
                                    list_pos++;
                                    if (1 - coneStatus[vv.idx()])
                                    {
                                        max_list[list_pos].cone_num++;
                                        max_list[list_pos].cone_list.push_back(vv.idx());
                                    }
                                    max_list[list_pos].v_list.push_back(vv.idx());
                                    visit_status[vv.idx()] = 1;
                                    break;
                                }
                                else if ((vector_gauss_curvature[vv.idx()] > 0) == max_list[list_pos].sign)
                                {
                                    filter_status[vv.idx()] = true;
                                    v_q.push_front(vv.idx());
                                    max_list[list_pos].range_size += std::fabs(vector_gauss_curvature[vv.idx()]);
                                    //max_list[list_pos].range_size += 1;
                                    if (fabs(vector_gauss_curvature[vv.idx()]) > max_list[list_pos].max_u && coneStatus[vv.idx()] == 1 && (!mesh.is_boundary(vv)))
                                    {
                                        max_list[list_pos].max_u = fabs(vector_gauss_curvature[vv.idx()]);
                                        max_list[list_pos].max_id = vv.idx();
                                    }
                                    if (1 - coneStatus[vv.idx()])
                                    {
                                        max_list[list_pos].cone_num++;
                                        max_list[list_pos].cone_list.push_back(vv.idx());
                                    }
                                    max_list[list_pos].v_list.push_back(vv.idx());
                                    visit_status[vv.idx()] = 1;
                                }
                                else
                                {
                                    filter_status[vv.idx()] = true;
                                    visit_status[vv.idx()] = 2;
                                    v_q.push_back(vv.idx());
                                }
                            }
                            else
                            {
                                v_q.push_back(vv.idx());
                                visit_status[vv.idx()] = 1;
                            }
                        }
                        else if (visit_status[vv.idx()] == 2)
                        {
                            if (!filter_status[front])
                            {
                                filter_status[vv.idx()] = true;
                                v_q.push_front(vv.idx());
                                double max_temp_u = fabs(vector_gauss_curvature[vv.idx()]);
                                if (coneStatus[vv.idx()] == 0 || mesh.is_boundary(vv)) max_temp_u = 0;
                                GraphList temp(vv.idx(), max_temp_u, std::fabs(vector_gauss_curvature[vv.idx()]), 0, {}, {}, (vector_gauss_curvature[vv.idx()] > 0));
                                max_list.push_back(temp);
                                list_pos++;
                                if (1 - coneStatus[vv.idx()])
                                {
                                    max_list[list_pos].cone_num++;
                                    max_list[list_pos].cone_list.push_back(vv.idx());
                                }
                                max_list[list_pos].v_list.push_back(vv.idx());
                                visit_status[vv.idx()] = 1;
                                break;
                            }
                            if ((vector_gauss_curvature[vv.idx()] > 0) == max_list[list_pos].sign)
                            {
                                filter_status[vv.idx()] = true;
                                v_q.push_front(vv.idx());
                                max_list[list_pos].range_size += std::fabs(vector_gauss_curvature[vv.idx()]);
                                //max_list[list_pos].range_size += 1;
                                if (fabs(vector_gauss_curvature[vv.idx()]) > max_list[list_pos].max_u && coneStatus[vv.idx()] == 1 && (!mesh.is_boundary(vv)))
                                {
                                    max_list[list_pos].max_u = fabs(vector_gauss_curvature[vv.idx()]);
                                    max_list[list_pos].max_id = vv.idx();
                                }
                                if (1 - coneStatus[vv.idx()])
                                {
                                    max_list[list_pos].cone_num++;
                                    max_list[list_pos].cone_list.push_back(vv.idx());
                                }
                                max_list[list_pos].v_list.push_back(vv.idx());
                                visit_status[vv.idx()] = 1;
                            }
                        }
                    }
                }

                std::vector<int> sort_id;
                for (int i = 0; i < max_list.size(); i++)
                {
                    sort_id.push_back(i);
                }
                std::sort(sort_id.begin(), sort_id.end(), [&](const auto& v1_idx, const auto& v2_idx) {
                    return max_list[v1_idx].range_size / (max_list[v1_idx].cone_num + 1) > max_list[v2_idx].range_size / (max_list[v2_idx].cone_num + 1);
                    //return max_list[v1_idx].range_size  > max_list[v2_idx].range_size ;
                    });

                std::vector<int> update_list;
                for (size_t i = 0; i < max_list.size(); i++)
                {
                    if (max_list[sort_id[i]].cone_num < 2)
                    {
                        update_list.push_back(max_list[sort_id[i]].max_id);
                        add_count++;
                    }

                    if (add_count == addNum) break;
                }
                if (update_list.size() < 1)
                {
                    //std::cout << " add wrong !" << std::endl;
                    for (size_t i = 0; i < std::min(size_t(addNum), sort_id.size()); i++)
                    {
                        update_list.push_back(max_list[sort_id[i]].max_id);
                    }
                }


                add_count = 0;
                for (size_t i = 0; i < update_list.size(); i++)
                {
                    // check 2-ring
                    bool is_update = true;
                    for (auto vv : mesh.vv_range(mesh.vertex_handle(update_list[i])))
                    {
                        if (coneStatus[vv.idx()] == 0) is_update = false;
                        for (auto vvv : mesh.vv_range(vv))
                        {
                            if (coneStatus[vv.idx()] == 0) is_update = false;
                        }
                    }
                    if (is_add_zero) is_update = true;
                    //if (is_update && update_list[i] != 0)
                    if (is_update && !is_restricted(update_list[i]) && coneStatus[update_list[i]] == 1)
                    {
                        /*if (solver_choose == 0)
                        {
                            cholmod_s->Update_Factorization(update_list[i], coneStatus);
                        }*/

                        coneStatus[update_list[i]] = 0;
                        coneList.push_back(update_list[i]);
                        coneInteger[update_list[i]] = 0;
                        cone_num++;
                        add_count++;
                    }
                }
                is_add_zero = (add_count == 0);

                if (add_count < addNum)
                {
                    //int add_num = addNum - add_count;
                    curvature_rank_id.resize(vN);
                    for (int i = 0; i < vN; ++i)
                    {
                        curvature_rank_id[i] = i;
                    }

                    std::sort(curvature_rank_id.begin(), curvature_rank_id.end(), [&](const auto& v1_idx, const auto& v2_idx) {
                        return fabs(vector_gauss_curvature[v1_idx]) > fabs(vector_gauss_curvature[v2_idx]);
                        });

                    //int newConeNum = 0;
                    for (int i = 0; i < vN; ++i)
                    {
                        OpenMesh::VertexHandle vh = mesh.vertex_handle(curvature_rank_id[i]);
                        if (coneStatus[vh.idx()] != 1)
                            continue;
                        if (!mesh.is_boundary(vh))
                        {
                            for (auto vv : mesh.vv_range(vh))
                            {
                                for (auto vvv : mesh.vv_range(vv))
                                {
                                    for (auto vvvv : mesh.vv_range(vvv))
                                    {
                                        for (auto vvvvv : mesh.vv_range(vvvv))
                                        {
                                            if (coneStatus[vvvvv.idx()] != 1)
                                            {
                                                goto several_for1;
                                            }
                                        }
                                    }
                                }
                            }
                            //if (curvature_rank_id[i] != 0)
                            if (!is_restricted(curvature_rank_id[i]) && coneStatus[curvature_rank_id[i]] == 1)
                            {
                                coneStatus[curvature_rank_id[i]] = 0;
                                coneList.push_back(curvature_rank_id[i]);
                                coneInteger[curvature_rank_id[i]] = 0;
                                //++newConeNum;
                                ++add_count;
                            }
                        several_for1:;
                        }
                        if (add_count >= addNum)
                            break;
                    }
                }

                if (add_count < addNum)
                {
                    for (int i = 0; i < vN; ++i)
                    {
                        OpenMesh::VertexHandle vh = mesh.vertex_handle(i);
                        if (coneStatus[vh.idx()] != 1)
                            continue;
                        if (!mesh.is_boundary(vh))
                        {
                            //if (curvature_rank_id[i] != 0)
                            if (!is_restricted(i) && coneStatus[i] == 1)
                            {
                                coneStatus[i] = 0;
                                coneList.push_back(i);
                                coneInteger[i] = 0;
                                //++newConeNum;
                                ++add_count;
                            }
                        }
                        if (add_count >= addNum)
                            break;
                    }
                }
                /*std::vector<int> corner_id;
                dprint(vector_gauss_curvature[0]);
                for (int i = 0; i < vector_gauss_curvature.size(); ++i)
                {
                    double tt = std::fabs(vector_gauss_curvature[i] / M_PI_2);
                    int tt_int = std::round(tt);
                    if (std::fabs(tt - tt_int) < 0.2 && tt_int != 0)
                    {
                        dprint(tt, tt_int);
                        corner_id.push_back(i);
                    }
                }
                int changeNum = std::min(addNum, (int)corner_id.size());
                for (int i = 0; i < changeNum; ++i)
                {
                    coneInteger[coneList[addNum - i - 1]] = INT_MAX;
                    coneStatus[coneList[addNum - i - 1]] = 1;
                    coneList[addNum - i - 1] = corner_id[i];
                    coneInteger[coneList[addNum - i - 1]] = 0;
                    coneStatus[coneList[addNum - i - 1]] = 0;
                }*/
            }
            else if (initial_cone_method == 2)
            {
                std::random_device rd;          
                std::mt19937 gen(rd());        

                std::uniform_int_distribution<int> dist(1, vN);

                std::vector<int> random_numbers;
                for (int i = 0; i < addNum; ++i) {
                    int r = dist(gen);
                    if (!mesh.is_boundary(mesh.vertex_handle(r)) && std::find(random_numbers.begin(),
                        random_numbers.end(), r) == random_numbers.end() && !is_restricted(r))
                    {
                        random_numbers.push_back(r);
                    }
                    else
                    {
                        i--;
                    }
                }
                for (auto id : random_numbers)
                {
                    coneList.push_back(id);
                    coneStatus[id] = 0;
                    coneInteger[id] = 0;
                }
            }
            else if (initial_cone_method == 3)
            {
                ConeOptimization ConeOpt;
                ConeOpt.Initialization(mesh, target_distortion);
                ConeOpt.Optimization();

                std::vector<std::pair<int, double>> cont;
                std::vector<int> flag(vN, 0);
                for (int i = 0; i < ConeOpt.kc.size(); ++i)
                {
                    if (fabs(ConeOpt.kc[i]) > 1e-9 && !mesh.is_boundary(mesh.vertex_handle(i)))
                    {
                        cont.emplace_back(i, ConeOpt.kc[i] / M_PI_2);
                        flag[i] = 1;
                    }
                }

                std::vector<std::pair<int, double>> oneCont;
                for (auto &cid : cont)
                {
                    //dprint(cid.first, cid.second);
                    int r = std::fabs(std::round(cid.second));
                    if (r == 0) r = 1;
                    double val = cid.second / r;
                    oneCont.emplace_back(cid.first, val);
                    if (r > 1)
                    {
                        int count = 1;
                        for (auto vv : mesh.vv_range(mesh.vertex_handle(cid.first)))
                        {
                            if (flag[vv.idx()] == 0)
                            {
                                oneCont.emplace_back(vv.idx(), val);
                                if (++count == r)
                                    break;
                            }
                        }
                    }
                }
                /*dprint();
                for (auto cid : oneCont)
                {
                    dprint(cid.first, cid.second);
                }*/
                std::sort(oneCont.begin(), oneCont.end(), [&](const auto& v1, const auto& v2)
                    {
                        return std::fabs(v1.second - std::round(v1.second)) < std::fabs(v2.second - std::round(v2.second));
                    });
                for (auto cid : oneCont)
                {
                    //dprint(cid.first, cid.second);
                }
                int maxIter = oneCont.size() > gurobi_MaxVarNum ? oneCont.size() - gurobi_MaxVarNum : gurobi_MaxVarNum;
                int sumInt = 0;
                for (int i = 0; i < maxIter; ++i)
                {
                    coneList.push_back(oneCont[i].first);
                    coneStatus[oneCont[i].first] = 0;
                    int intVal = std::round(oneCont[i].second);
                    if (std::fabs(sumInt) > gurobi_MaxVarNum && sumInt * intVal > 0)
                    {
                        intVal = 0;
                    }
                    coneInteger[oneCont[i].first] = intVal;
                    sumInt += intVal;
                }
                if (oneCont.size() > gurobi_MaxVarNum)
                {
                    sumInt = ksum - sumInt;
                    int sign = sumInt > 0 ? 1 : -1;
                    sumInt *= sign;
                    dprintbug(sumInt < gurobi_MaxVarNum, "sumInt too big");
                    for (int i = maxIter; i < maxIter + sumInt; ++i)
                    {
                        coneList.push_back(oneCont[i].first);
                        coneStatus[oneCont[i].first] = 0;
                        coneInteger[oneCont[i].first] = sign;
                    }
                    for (int i = maxIter + sumInt; i < oneCont.size(); ++i)
                    {
                        coneList.push_back(oneCont[i].first);
                        coneStatus[oneCont[i].first] = 0;
                        coneInteger[oneCont[i].first] = 0;
                    }
                }
                for (auto cid : coneList)
                {
                    //dprint(cid, coneInteger[cid]);
                }
                /*sumInt = ksum - sumInt;
                dprintbug(std::fabs(sumInt) < gurobi_MaxVarNum, "sumInt too big");
                int sign = sumInt > 0 ? 1 : -1;
                for (int i = 0; i < std::fabs(sumInt); ++i)
                {
                    coneList.push_back()
                }*/
            }
            else
            {
                dprintbug(false, "non-defined initial cone method");
            }
            if (coneList.size() < addNum)
            {
                int count = addNum;
                for (auto v : mesh.vertices())
                {
                    if (!v.is_boundary() && coneStatus[v.idx()] == 1 && is_restricted(v.idx()))
                    {
                        coneList.push_back(v.idx());
                        coneInteger[v.idx()] = 0;
                        coneStatus[v.idx()] = 0;
                        ++count;
                    }
                    if (coneList.size() == count)
                        break;
                }
            }
        }
        else
        {
            /*if (non_zero_cones() > gurobi_MaxVarNum)
            {
                add_cone_method = 1;
            }
            else
            {
                add_cone_method = 0;
            }*/
            if (add_cone_method == 0)
            {
                cone_num = coneList.size();
                int add_num = add_cone_num();
                
                int add_count = 0;
                // -1: not visited,
                // 0 : visited,
                // 1 : visited unsigned,
                // 2 : visited unsigned revisited 
                std::vector<int> visit_status(vN, -1);
                std::vector<bool> filter_status(vN, false);
                max_list.clear();
                visit_status[0] = 1;
                std::deque<int> v_q;
                v_q.push_back(0);
                int list_pos = -1;
                double filter_ratio = current_distortion;
                if (current_distortion > 2.0)
                {
                    filter_ratio /= current_distortion;
                }
                if (fabs(u[0]) > filter_ratio)
                {
                    filter_status[0] = true;
                    double max_temp_u = fabs(u[0]);
                    if (coneStatus[0] == 0 || mesh.is_boundary(mesh.vertex_handle(0))) max_temp_u = 0;
                    //max_id, max_u, range_size, cone_num, v_list, cone_list, sign
                    GraphList temp(0, max_temp_u, u[0] * u[0] * vector_area[0], 0, {}, {}, (u[0] > 0));
                    max_list.push_back(temp);
                    list_pos++;
                    if (1 - coneStatus[0])
                    {
                        max_list[list_pos].cone_num++;
                        max_list[list_pos].cone_list.push_back(0);
                    }
                    max_list[list_pos].v_list.push_back(0);
                }
                else
                {
                    filter_status[0] = false;
                }
                while (!v_q.empty())
                {
                    int front = v_q.front();
                    v_q.pop_front();

                    if (visit_status[front] == 2)
                    {
                        double max_temp_u = fabs(u[front]);
                        if (coneStatus[front] == 0) max_temp_u = 0;
                        GraphList temp(front, max_temp_u, u[front] * u[front] * vector_area[front], 0, {}, {}, (u[front] > 0));
                        max_list.push_back(temp);
                        list_pos++;
                        if (1 - coneStatus[front])
                        {
                            max_list[list_pos].cone_num++;
                            max_list[list_pos].cone_list.push_back(front);
                        }
                        max_list[list_pos].v_list.push_back(front);
                        visit_status[front] = 1;
                    }
                    for (auto vv : mesh.vv_range(mesh.vertex_handle(front)))
                    {
                        if (visit_status[vv.idx()] < 0)
                        {
                            if (fabs(u[vv.idx()]) > filter_ratio)
                            {
                                if (!filter_status[front])
                                {
                                    filter_status[vv.idx()] = true;
                                    v_q.push_front(vv.idx());
                                    double max_temp_u = fabs(u[vv.idx()]);
                                    if (coneStatus[vv.idx()] == 0 || mesh.is_boundary(vv)) max_temp_u = 0;
                                    GraphList temp(vv.idx(), max_temp_u, u[vv.idx()] * u[vv.idx()] * vector_area[vv.idx()], 0, {}, {}, (u[vv.idx()] > 0));
                                    max_list.push_back(temp);
                                    list_pos++;
                                    if (1 - coneStatus[vv.idx()])
                                    {
                                        max_list[list_pos].cone_num++;
                                        max_list[list_pos].cone_list.push_back(vv.idx());
                                    }
                                    max_list[list_pos].v_list.push_back(vv.idx());
                                    visit_status[vv.idx()] = 1;
                                    break;
                                }
                                else if ((u[vv.idx()] > 0) == max_list[list_pos].sign)
                                {
                                    filter_status[vv.idx()] = true;
                                    v_q.push_front(vv.idx());
                                    max_list[list_pos].range_size += u[vv.idx()] * u[vv.idx()] * vector_area[vv.idx()];
                                    //max_list[list_pos].range_size += 1;
                                    if (fabs(u[vv.idx()]) > max_list[list_pos].max_u && coneStatus[vv.idx()] == 1 && (!mesh.is_boundary(vv)))
                                    {
                                        max_list[list_pos].max_u = fabs(u[vv.idx()]);
                                        max_list[list_pos].max_id = vv.idx();
                                    }
                                    if (1 - coneStatus[vv.idx()])
                                    {
                                        max_list[list_pos].cone_num++;
                                        max_list[list_pos].cone_list.push_back(vv.idx());
                                    }
                                    max_list[list_pos].v_list.push_back(vv.idx());
                                    visit_status[vv.idx()] = 1;
                                }
                                else
                                {
                                    filter_status[vv.idx()] = true;
                                    visit_status[vv.idx()] = 2;
                                    v_q.push_back(vv.idx());
                                }
                            }
                            else
                            {
                                v_q.push_back(vv.idx());
                                visit_status[vv.idx()] = 1;
                            }
                        }
                        else if (visit_status[vv.idx()] == 2)
                        {
                            if (!filter_status[front])
                            {
                                filter_status[vv.idx()] = true;
                                v_q.push_front(vv.idx());
                                double max_temp_u = fabs(u[vv.idx()]);
                                if (coneStatus[vv.idx()] == 0 || mesh.is_boundary(vv)) max_temp_u = 0;
                                GraphList temp(vv.idx(), max_temp_u, u[vv.idx()] * u[vv.idx()] * vector_area[vv.idx()], 0, {}, {}, (u[vv.idx()] > 0));
                                max_list.push_back(temp);
                                list_pos++;
                                if (1 - coneStatus[vv.idx()])
                                {
                                    max_list[list_pos].cone_num++;
                                    max_list[list_pos].cone_list.push_back(vv.idx());
                                }
                                max_list[list_pos].v_list.push_back(vv.idx());
                                visit_status[vv.idx()] = 1;
                                break;
                            }
                            if ((u[vv.idx()] > 0) == max_list[list_pos].sign)
                            {
                                filter_status[vv.idx()] = true;
                                v_q.push_front(vv.idx());
                                max_list[list_pos].range_size += u[vv.idx()] * u[vv.idx()] * vector_area[vv.idx()];
                                //max_list[list_pos].range_size += 1;
                                if (fabs(u[vv.idx()]) > max_list[list_pos].max_u && coneStatus[vv.idx()] == 1 && (!mesh.is_boundary(vv)))
                                {
                                    max_list[list_pos].max_u = fabs(u[vv.idx()]);
                                    max_list[list_pos].max_id = vv.idx();
                                }
                                if (1 - coneStatus[vv.idx()])
                                {
                                    max_list[list_pos].cone_num++;
                                    max_list[list_pos].cone_list.push_back(vv.idx());
                                }
                                max_list[list_pos].v_list.push_back(vv.idx());
                                visit_status[vv.idx()] = 1;
                            }
                        }
                    }
                }

                if (current_iteration_times > 1500)
                {
                    int p = 0;
                }
                std::vector<int> sort_id;
                for (int i = 0; i < max_list.size(); i++)
                {
                    sort_id.push_back(i);
                }
                std::sort(sort_id.begin(), sort_id.end(), [&](const auto& v1_idx, const auto& v2_idx) {
                    return max_list[v1_idx].range_size / (max_list[v1_idx].cone_num + 1) > max_list[v2_idx].range_size / (max_list[v2_idx].cone_num + 1);
                    //return max_list[v1_idx].range_size  > max_list[v2_idx].range_size ;
                    });

                std::vector<int> update_list;
                for (size_t i = 0; i < max_list.size(); i++)
                {
                    if (max_list[sort_id[i]].cone_num < 2)
                    {
                        update_list.push_back(max_list[sort_id[i]].max_id);
                        add_count++;
                    }

                    if (add_count == add_num) break;
                }
                if (update_list.size() < 1)
                {
                    //std::cout << " add wrong !" << std::endl;
                    for (size_t i = 0; i < std::min(size_t(add_num), sort_id.size()); i++)
                    {
                        update_list.push_back(max_list[sort_id[i]].max_id);
                    }
                }


                add_count = 0;
                for (size_t i = 0; i < update_list.size(); i++)
                {
                    // check 2-ring
                    bool is_update = true;
                    for (auto vv : mesh.vv_range(mesh.vertex_handle(update_list[i])))
                    {
                        if (coneStatus[vv.idx()] == 0) is_update = false;
                        for (auto vvv : mesh.vv_range(vv))
                        {
                            if (coneStatus[vv.idx()] == 0) is_update = false;
                        }
                    }
                    if (is_add_zero) is_update = true;
                    //if (is_update && update_list[i]!= 0)
                    if (is_update && !is_restricted(update_list[i]) && coneStatus[update_list[i]] == 1)
                    {
                        /*if (solver_choose == 0)
                        {
                            cholmod_s->Update_Factorization(update_list[i], coneStatus);
                        }*/

                        coneStatus[update_list[i]] = 0;
                        coneList.push_back(update_list[i]);
                        coneInteger[update_list[i]] = 0;
                        cone_num++;
                        add_count++;
                    }
                    if (add_count == add_num)
                        break;
                }
                is_add_zero = (add_count == 0);

                if (is_add_zero)
                {
                    add_count = 0;
                    std::vector<int> update_list;
                    for (size_t i = 0; i < max_list.size(); i++)
                    {
                        //if (max_list[sort_id[i]].cone_num < 2)
                        {
                            update_list.push_back(max_list[sort_id[i]].max_id);
                            //add_count++;
                        }

                        //if (add_count == add_num) break;
                    }
                    if (update_list.size() < 1)
                    {
                        //std::cout << " add wrong !" << std::endl;
                        for (size_t i = 0; i < std::min(size_t(add_num), sort_id.size()); i++)
                        {
                            update_list.push_back(max_list[sort_id[i]].max_id);
                        }
                    }


                    add_count = 0;
                    for (size_t i = 0; i < update_list.size(); i++)
                    {
                        // check 2-ring
                        bool is_update = true;
                        for (auto vv : mesh.vv_range(mesh.vertex_handle(update_list[i])))
                        {
                            if (coneStatus[vv.idx()] == 0) is_update = false;
                            for (auto vvv : mesh.vv_range(vv))
                            {
                                if (coneStatus[vv.idx()] == 0) is_update = false;
                            }
                        }
                        if (is_add_zero) is_update = true;
                        //if (is_update && update_list[i]!= 0)
                        if (is_update && !is_restricted(update_list[i]) && coneStatus[update_list[i]] == 1)
                        {
                            /*if (solver_choose == 0)
                            {
                                cholmod_s->Update_Factorization(update_list[i], coneStatus);
                            }*/

                            coneStatus[update_list[i]] = 0;
                            coneList.push_back(update_list[i]);
                            coneInteger[update_list[i]] = 0;
                            cone_num++;
                            add_count++;
                        }
                        if (add_count == add_num)
                            break;
                    }
                }

                info_list.emplace_back(info_list.size(), timeFunc.timeMark["total"].second,
                    current_iteration_times, current_distortion, coneList.size() - prev_cone_num, add_num);
            }
            else if (add_cone_method == 1)
            {
                new_add_cone_method();
            }
            else
            {
                dprintbug(false, "non-define add cone method");
            }
        }
        
#if code_for_different_h_test
        if (isinit)
        {
            coneList.clear();
            //coneList = { 4369,1270,3612,3891,4267,1260,1258,3497 };
            coneList = { 1425,1332,3099,3155,1530,3612,1299,1384 };
            coneStatus.assign(vN, 1);
            coneInteger.assign(vN, INT_MAX);
            for (auto cid : coneList)
            {
                coneStatus[cid] = 0;
                coneInteger[cid] = 0;
            }
        }
        else
        {
            current_iteration_times = iteration_times + 1;
            return;
        }
#endif

        if (iteration_info)
        {
            dprint("#Added Cones:", coneList.size() - prev_cone_num);
        }
        timeFunc.end("addCones");

        for (int i = prev_cone_num; i < coneList.size(); ++i)
        {
            CholeskyUpdate(coneList[i], true);
        }
        if (isinit)
        {
            CholeskyUpdate(special_v, false);
        }
        if (iteration_times == 0)
        {
            //return;
        }
        /*for (auto vv : mesh.vv_range(mesh.vertex_handle(2515)))
        {
            std::cout << vv.idx() << " ";
        }
        int ccc = 2515;
        coneInteger[ccc] = coneInteger[coneList[8]];
        coneList[8] = ccc;*/
        if (coneList.size() <= gurobi_MaxVarNum)
        {
            energycof->update(std::vector<int>(), coneList, coneInteger);
            gurobiSolve(coneList, ksum, true, std::vector<int>());
            /*int id[12] = { -1, 0, 1, 0, 1, 1, 0, 1, -1, -1, 0, -1 };
            for (int i = 0; i < 12; ++i)
            {
                coneInteger[coneList[i]] = id[i];
            }
            seamInt(0) = 1; seamInt(1) = 0;*/
            //dprint(seamInt(0), seamInt(1));
            updateEnergyAndVH(coneList, coneInteger);
        }
        else
        {
            static int dan_shuang = 0;
            ++dan_shuang;
            //if (dan_shuang % 2 == 0)
            /*bool fff = false;
            if (coneList.size() > 60 && coneList.size() - prev_cone_num > 3)
            {
                fff = true;
                int p = 0;
                current_iteration_times = iteration_times + 1;
                gurobi_MaxVarNum = 10;
            }*/
            {
                auto cl = searchVariableCones(std::min(gurobi_MaxVarNum, int(coneList.size() - prev_cone_num)));
                /*if (fff)
                {

                }*/
                int target_sum = 0;
                std::for_each(cl.begin(), cl.end(), [&](int r) { target_sum += coneInteger[r]; });
                std::vector<int> fixedCones;
                fixedCones.reserve(coneList.size() - cl.size());
                for_each(coneList.begin(), coneList.end(),
                    [&](int id) {if (std::find(cl.begin(), cl.end(), id) == cl.end()) {
                    fixedCones.push_back(id);
                }});
                energycof->update(fixedCones, cl, coneInteger);
                gurobiSolve(cl, target_sum, true, std::vector<int>());
                updateEnergyAndVH(coneList, coneInteger);
            }
            //else
            if (prev_energy >= current_energy/*||fff*/)
            {
                auto cl = searchChangableCones(std::min(gurobi_MaxVarNum, int(coneList.size() - prev_cone_num)));
                int target_sum = 0;
                std::for_each(cl.begin(), cl.end(), [&](int r) { target_sum += coneInteger[r]; });
                std::vector<int> fixedCones;
                fixedCones.reserve(coneList.size() - cl.size());
                for_each(coneList.begin(), coneList.end(),
                    [&](int id) {if (std::find(cl.begin(), cl.end(), id) == cl.end()) {
                    fixedCones.push_back(id);
                }});
                energycof->update(fixedCones, cl, coneInteger);
                gurobiSolve(cl, target_sum, true, std::vector<int>());
                updateEnergyAndVH(coneList, coneInteger);
            }

        }
        if (isinit)
        {
            initial_distortion = current_distortion;
        }
        /*dprint(u(71), u(91));
        dprint(u(72), u(90));
        dprint(u(73), u(89));
        dprintwithprecision(15, current_distortion*current_distortion, current_energy*current_energy);*/
        updateStat = moving;
    }

    void IntConesMover::relocateCones()
    {
        if (is_highgenus)
        {
            return;
        }
        timeFunc.begin("relocateCones");
#if 0
        auto move_list = coneList;
        //while (!move_list.empty())
        while (true)
        {
            //for (auto mid : move_list)
            for (int i = 0 ;i < move_list.size(); ++i)
            {
                int mid = move_list[i];
                if (coneInteger[mid] == 0)
                    continue;
                std::set<int> nearby;
                for (auto vv : mesh.vv_range(mesh.vertex_handle(mid)))
                {
                    for (auto vvv : mesh.vv_range(vv))
                    {
                        if (!is_restricted(vvv.idx()) && !mesh.is_boundary(vvv) && coneStatus[vvv.idx()] == 1)
                            nearby.insert(vvv.idx());
                    }
                    /*if (!is_restricted(vv.idx()) && !mesh.is_boundary(vv) && coneStatus[vv.idx()] == 1)
                        nearby.insert(vv.idx());*/
                }
                std::vector<std::pair<int, double>> pos_energy;
//#pragma omp parallel for
                for (auto nb : nearby)
                {
                    auto cs = coneStatus;
                    auto ci = coneInteger;
                    auto cl = coneList;
                    cs[mid] = 1;
                    cs[nb] = 0;
                    ci[nb] = ci[mid];
                    ci[mid] = INT_MAX;
                    cl[i] = nb;
                    energycof->update(cl, ci, seamInt);
                    double distor = energycof->calcEnergy(free_c, deltah);
                    if (distor < current_distortion)
                    {
                        pos_energy.emplace_back(nb, distor);
                        /*coneStatus = cs;
                        coneInteger = ci;
                        coneList = cl;*/
                    }
                }
                if (pos_energy.empty())
                {

                }
                else
                {
                    std::sort(pos_energy.begin(), pos_energy.end(),
                        [](const std::pair<int, double>& a, const std::pair<int, double>& b) {
                            return a.second < b.second;
                        });
                    coneStatus[mid] = 1;
                    coneStatus[pos_energy.front().first] = 0;
                    coneInteger[pos_energy.front().first] = coneInteger[mid];
                    coneInteger[mid] = INT_MAX;
                    coneList[i] = pos_energy.front().first;
                    //dprint("success relocation:", current_distortion, pos_energy.front().second);
                    prev_energy = current_energy;
                    current_distortion = pos_energy.front().second;
                    current_energy = current_distortion;
                }
            }
            break;
        }
#else
        for (size_t i = 0; i < coneList.size(); i++)
        {
            while (true)
            {
                int id = coneList[i];
                if (coneInteger[id] == 0)
                    break;
                int opt_id = -1;
                double value = 0;
                opt_id = Calc_Gradient(id, value);
                if (opt_id > -1)
                {
                    auto cs = coneStatus;
                    auto ci = coneInteger;
                    auto cl = coneList;
                    cs[id] = 1;
                    cs[opt_id] = 0;
                    ci[opt_id] = ci[id];
                    ci[id] = INT_MAX;
                    cl[i] = opt_id;
                    energycof->update(cl, ci, seamInt);
                    double ener = energycof->calcEnergy(free_c, deltah);
                    if (ener < current_energy)
                    {
                        prev_energy = current_energy;
                        current_energy = ener;
                        coneStatus = std::move(cs);
                        coneList = std::move(cl);
                        coneInteger = std::move(ci);

#if code_for_ablation_study_of_reducing_frequency
                        energycof->update(std::vector<int>(), coneList, coneInteger);
                        gurobiSolve(coneList, ksum, true, std::vector<int>());
                        updateEnergyAndVH(coneList, coneInteger);
#else
                        updateUH();
#endif
                    }
                    else
                    {
                        break;
                    }
                }
                else
                {
                    break;
                }
            }
        }


#if 0
        auto move_list = coneList;
        //while (!move_list.empty())
        while (true)
        {
            //for (auto mid : move_list)
            for (int i = 0; i < move_list.size(); ++i)
            {
                int mid = move_list[i];
                if (coneInteger[mid] == 0)
                    continue;
                std::set<int> nearby;
                for (auto vv : mesh.vv_range(mesh.vertex_handle(mid)))
                {
                    /*for (auto vvv : mesh.vv_range(vv))
                    {
                        if (!is_restricted(vvv.idx()) && !mesh.is_boundary(vvv) && coneStatus[vvv.idx()] == 1)
                            nearby.insert(vvv.idx());
                    }*/
                    if (!is_restricted(vv.idx()) && !mesh.is_boundary(vv) && coneStatus[vv.idx()] == 1)
                        nearby.insert(vv.idx());
                }
                std::vector<std::pair<int, double>> pos_energy;
                //#pragma omp parallel for
                for (auto nb : nearby)
                {
                    auto cs = coneStatus;
                    auto ci = coneInteger;
                    auto cl = coneList;
                    cs[mid] = 1;
                    cs[nb] = 0;
                    ci[nb] = ci[mid];
                    ci[mid] = INT_MAX;
                    cl[i] = nb;
                    energycof->update(cl, ci, seamInt);
                    double distor = energycof->calcEnergy(free_c, deltah);
                    if (distor < current_distortion)
                    {
                        pos_energy.emplace_back(nb, distor);
                        /*coneStatus = cs;
                        coneInteger = ci;
                        coneList = cl;*/
                    }
                }
                if (pos_energy.empty())
                {
                }
                else
                {
                    std::sort(pos_energy.begin(), pos_energy.end(),
                        [](const std::pair<int, double>& a, const std::pair<int, double>& b) {
                            return a.second < b.second;
                        });
                    coneStatus[mid] = 1;
                    coneStatus[pos_energy.front().first] = 0;
                    coneInteger[pos_energy.front().first] = coneInteger[mid];
                    coneInteger[mid] = INT_MAX;
                    coneList[i] = pos_energy.front().first;
                    //dprint("success relocation:", current_distortion, pos_energy.front().second);
                    prev_energy = current_energy;
                    current_distortion = pos_energy.front().second;
                    current_energy = current_distortion;
                }
            }
            break;
        }
#endif

#endif
        timeFunc.end("relocateCones");
    }

    void IntConesMover::moveCones()
    {
        timeFunc.begin("moveCones");
        updateStat = updateStatus::moving;
        std::vector<MovePair> move_list;
        for (size_t i = 0; i < coneList.size(); i++)
        {
            int id = coneList[i];
//#if COULD_MOVE_TO_CONES
            /*if (coneInteger[id] == 0)
            {
                continue;
            }*/
//#endif
            int opt_id = -1;
            double value = 0;
            opt_id = Calc_Gradient(id, value);
            if (opt_id > -1)
            {
                MovePair temp(id, opt_id, value, i);
                move_list.push_back(temp);
            }
        }
        //move_list.clear();

        std::sort(move_list.begin(), move_list.end(), [](MovePair x, MovePair y) -> bool {
            return x.value > y.value;
            });
        auto cs = coneStatus;
        auto ci = coneInteger;
        auto cl = coneList;
        bool changeflag = false;
        for (size_t i = 0; i < move_list.size(); i++)
        {
            int src = move_list[i].src;
            int tar = move_list[i].tar;
            int lid = move_list[i].list_id;
            if (cs[tar] > 0)
            {
                changeflag = true;
                cs[src] = 1;
                cs[tar] = 0;
                ci[tar] = ci[src];
                ci[src] = INT_MAX;
                cl[lid] = tar;
            }
#if COULD_MOVE_TO_CONES
            else if (cs[tar] == 0 && ci[src] == 0)
            {
                changeflag = true;
                std::swap(ci[src], ci[tar]);
            }
#endif
            if (move_list[i].value < move_para)
            {
                break;
            }
        }
        timeFunc.end("moveCones");
        if (!changeflag)
        {
            updateStat = removing;
            return;
        }

        /*int ccc = 2175;
        ci[ccc] = ci[cl[1]];
        cl[1] = ccc;*/
        energycof->update(cl, ci, seamInt);
        
        double distor = energycof->calcEnergy(free_c, deltah);

        if (iteration_info)
        {
            dprint("Moving energy:", distor, current_energy);
        }
        if (distor >= current_energy)
        {
            if (remove_iteration % jump_remove_frequency == 0)
            {
                updateStat = removing;
            }
            else
            {
                updateStat = adding;
            }
            relocateCones();
            ++remove_iteration;
        }
        else
        {
            for (size_t i = 0; i < move_list.size(); i++)
            {
                int src = move_list[i].src;
                int tar = move_list[i].tar;
                if (cs[tar] > 0)
                {
                    CholeskyUpdate(src, false);
                    CholeskyUpdate(tar, true);
                }
                if (move_list[i].value < move_para)
                {
                    break;
                }
            }
            prev_energy = current_energy;
            current_energy = distor;
            coneStatus = std::move(cs);
            coneList = std::move(cl);
            coneInteger = std::move(ci);

#if code_for_ablation_study_of_reducing_frequency
            energycof->update(std::vector<int>(), coneList, coneInteger);
            gurobiSolve(coneList, ksum, true, std::vector<int>());
            updateEnergyAndVH(coneList, coneInteger);
#else
            updateUH();
#endif

        }
    }

    void IntConesMover::removeCones(bool is_final)
    {
        timeFunc.begin("removeCones");
        int prev_cone_num = coneList.size();
        struct conePair
        {
            int a = -1; int b = -1; int dist = -1;
            conePair() {}
            conePair(int a_,int b_,int dist_):a(a_),b(b_),dist(dist_){}
        };
        struct CompareDist {
            bool operator()(const conePair& lhs, const conePair& rhs) const {
                return lhs.dist > rhs.dist; 
            }
        };
        auto removeVal = [&](std::vector<int>& vec, int val)
            {
                vec.erase(std::remove(vec.begin(), vec.end(), val), vec.end());
            };
        std::priority_queue<conePair, std::vector<conePair>, CompareDist> pq;

        auto cones = coneList;

        while (!cones.empty())
        {
            int id = cones.back();
            int pid = -1;
            std::vector<int> dist(vN, -1);
            std::queue<OpenMesh::VertexHandle> vq;
            vq.push(mesh.vertex_handle(id));
            dist[id] = 0;
            while (!vq.empty())
            {
                OpenMesh::VertexHandle vh = vq.front();
                if (dist[vh.idx()] > pair_maxdist_ratio * vN)
                {
                    break;
                }
                vq.pop();
                for (auto vv : mesh.vv_range(vh))
                {
                    if (coneStatus[vv.idx()] == 0 && vv.idx() != id && 
                        coneInteger[vv.idx()] * coneInteger[id] < 0)
                    {
                        if (std::find(cones.begin(), cones.end(), vv.idx()) != cones.end())
                        {
                            pid = vv.idx();
                            pq.emplace(id, vv.idx(), dist[vh.idx()] + 1);
                            goto find_another_cone;
                        }
                    }
                    if (dist[vv.idx()] < 0)
                    {
                        dist[vv.idx()] = dist[vh.idx()] + 1;
                        vq.push(vv);
                    }
                }
            }
            //dprint(id);
            removeVal(cones, id);
            continue;
        find_another_cone:;
            //dprint(id, pid);
            removeVal(cones, id);
            removeVal(cones, pid);
        }

        double the_ener = current_energy;
        while (!pq.empty())
        {
            auto pair = pq.top();
            pq.pop();
            auto cl = coneList;
            auto ci = coneInteger;
            int* larger, *smaller;
            if (abs(ci[pair.a]) >= abs(ci[pair.b]))
            {
                larger = &pair.a; smaller = &pair.b;
            }
            else
            {
                larger = &pair.b; smaller = &pair.a;
            }
            std::vector<int> remove_id;
            if (ci[pair.a] + ci[pair.b] == 0)
            {
                removeVal(cl, *larger);
                ci[*larger] = INT_MAX;
                remove_id.push_back(*larger);
            }
            removeVal(cl, *smaller);
            ci[*smaller] = INT_MAX;
            remove_id.push_back(*smaller);

            energycof->update(cl, ci, seamInt);
            double ener = energycof->calcEnergy(free_c, deltah);
            /*if ((is_final && ener < target_distortion) || (!is_final &&
                (ener - the_ener) / the_ener < remove_distortionUp_threshold))
            {
                prev_energy = current_energy;
                current_energy = ener;
                coneList = cl;
                coneInteger = ci;
                coneStatus.assign(vN, 1);
                for (auto co : coneList)
                {
                    coneStatus[co] = 0;
                }
                updateUH();
                remove_distortionUp_threshold *= remove_threshold_decreasing_rate;
            }*/
            if ((is_final && ener < target_distortion) || (!is_final &&
                (ener - the_ener) / the_ener < remove_distortionUp_threshold))
            {
                for (auto rid : remove_id)
                {
                    if (coneManager.if_remove_repeatedly(rid))
                    {
                        continue;
                    }
                }
                /*if (is_final && ener < target_distortion)
                {
                    dprint(non_zero_cones());
                    coneList = cl;
                    dprint(non_zero_cones());
                    dprintbug(false, "delete cones in last");
                }*/
               // dprint(current_iteration_times);
                //dprint("ccc:", current_distortion);
                //Sleep(3000);
                //std::this_thread::sleep_for(std::chrono::seconds(3));
                prev_energy = current_energy;
                current_energy = ener;
                coneList = cl;
                coneInteger = ci;
                coneStatus.assign(vN, 1);
                for (auto co : coneList)
                {
                    coneStatus[co] = 0;
                }
                for (auto id : remove_id)
                {
                    CholeskyUpdate(id, false);
                }
                updateUH();
                //dprint("ccc:", current_distortion);
                remove_distortionUp_threshold *= remove_threshold_decreasing_rate;
                if (add_cone_iteration_times % 20 == 0)
                {
                    //remove_distortionUp_threshold=input_parameters["parameters"]["remove_distortionUp_threshold"].get<double>();
                }
            }
        }
        //remove_distortionUp_threshold = input_parameters["parameters"]["remove_distortionUp_threshold"].get<double>();

        if (iteration_info)
        {
            dprint("#Removed Cones:", prev_cone_num - coneList.size());
        }
        updateStat = adding;
        timeFunc.end("removeCones");
    }

    std::vector<int> IntConesMover::searchVariableCones(int newConeNum)
    {
        timeFunc.begin("searchVariableCones");
        if (coneList.size() <= gurobi_MaxVarNum)
        {
            dprint("coneList.size() <= gurobi_MaxVarNum");
            exit(0);
        }
        std::vector<int> varCones(coneList.end() - newConeNum, coneList.end());
        std::vector<int> flag(vN, 0);
        std::queue<int> vq;
        std::for_each(varCones.begin(), varCones.end(), [&](int r) { flag[r] = 1; vq.push(r); });
        while (varCones.size() < gurobi_MaxVarNum && !vq.empty())
        {
            int id = vq.front();
            vq.pop();
            for (auto vv : mesh.vv_range(mesh.vertex_handle(id)))
            {
                if (flag[vv.idx()] == 0)
                {
                    flag[vv.idx()] = 1;
                    vq.push(vv.idx());
                }
                if (coneStatus[vv.idx()] == 0 && std::find(varCones.begin(), varCones.end(), vv.idx()) == varCones.end())
                {
                    varCones.push_back(vv.idx());
                }
            }
        }
        timeFunc.end("searchVariableCones");
        if (iteration_info)
        {
            dprint("varCones:", varCones.size());
        }
        return varCones;
    }

    std::vector<int> IntConesMover::searchChangableCones(int newConeNum)
    {
        timeFunc.begin("searchChangableCones");
        std::sort(max_list.begin(), max_list.end(), [&](const auto& v1, const auto& v2) {
            return std::fabs(v1.range_size) > std::fabs(v2.range_size); }
        );
        int positve_num = 0, negative_num = 0;
        std::vector<int> changable_cones(coneList.end() - newConeNum, coneList.end());
        std::vector<int> visited_flag(vN, 0);
        for (auto cid : changable_cones)
        {
            visited_flag[cid] = 1;
        }
        int selected_num = (gurobi_MaxVarNum - newConeNum) / 2;
        for (auto& ml : max_list)
        {
            if (ml.sign && positve_num < selected_num)
            {
                std::vector<std::pair<int, double>> id_u;
                id_u.reserve(ml.cone_list.size());
                for (auto cid : ml.cone_list)
                {
                    id_u.emplace_back(cid, u(cid));
                }
                //the integers on this region need to increase
                //so choose the cone with largest u
                std::sort(id_u.begin(), id_u.end(), [&](const auto& v1, const auto& v2) {
                    return v1.second > v2.second;
                });
                int add_num = 0;
                for (auto &data : id_u)
                {
                    if (visited_flag[data.first] == 0 && coneInteger[data.first] < integer_bound.second)
                    {
                        changable_cones.push_back(data.first);
                        visited_flag[data.first] = 1;
                        ++add_num;
                        ++positve_num;
                    }
                    if (add_num >= 2)
                    {
                        break;
                    }
                }
            }
            else if (!ml.sign && negative_num < selected_num)
            {
                std::vector<std::pair<int, double>> id_u;
                id_u.reserve(ml.cone_list.size());
                for (auto cid : ml.cone_list)
                {
                    id_u.emplace_back(cid, u(cid));
                }
                //the integers on this region need to decrease
                //so choose the cone with smallest u
                std::sort(id_u.begin(), id_u.end(), [&](const auto& v1, const auto& v2) {
                    return v1.second < v2.second;
                    });
                int add_num = 0;
                for (auto& data : id_u)
                {
                    if (visited_flag[data.first] == 0 && coneInteger[data.first] > integer_bound.first)
                    {
                        changable_cones.push_back(data.first);
                        visited_flag[data.first] = 1;
                        ++add_num;
                        ++negative_num;
                    }
                    if (add_num >= 2)
                    {
                        break;
                    }
                }
            }
        }
        timeFunc.end("searchChangableCones");
        if (iteration_info)
        {
            dprint("changable cones:", changable_cones.size());
        }
        return changable_cones;
    }

    bool IntConesMover::updateEnergyAndVH(std::vector<int>& cl, std::vector<int>& ci)
    {
        energycof->update(cl, ci, seamInt);
        double distor = energycof->calcEnergy(free_c, deltah);
        prev_energy = current_energy;
        current_energy = distor;
        updateUH();
        return true;
    }

    void IntConesMover::CholeskyUpdate(int id, bool ordinary2cone)
    {
        return;
        double sqrt_sum = 0;
        for (auto& pair : lap_map[id])
        {
            sqrt_sum += pair.second * pair.second * 4;
        }
        double bpp = ordinary2cone ? (1 - lap_map[id][id]) : (lap_map[id][id] - 1);
        sqrt_sum -= lap_map[id][id] * lap_map[id][id] * 4 - bpp * bpp;
        sqrt_sum = sqrt(sqrt_sum);
        double lamb[2] = { 0.5 * (bpp + sqrt_sum),0.5 * (bpp - sqrt_sum) };
        sqrt_sum = (sqrt_sum * sqrt_sum - bpp * bpp) * 0.25;
        double normlizer[2] = { sqrt(lamb[0] / (sqrt_sum + lamb[0] * lamb[0])),
            sqrt(-lamb[1] / (sqrt_sum + lamb[1] * lamb[1])) };

        int inner_size = lap_map[id].size();
        cholmod_triplet* ctri = cholmod_allocate_triplet(vN, 1, inner_size, 0, CHOLMOD_REAL, cm);
        ctri->nnz = inner_size;
        int* ci = (int*)ctri->i;
        int* cj = (int*)ctri->j;
        double* cx = (double*)ctri->x;

        int count = 0;
        for (auto& pair : lap_map[id])
        {
            if (pair.first == id)
            {
                cx[count] = lamb[0] * normlizer[0];
            }
            else
            {
                cx[count] = pair.second * normlizer[0] * (ordinary2cone ? -1.0 : 1.0);
            }
            ci[count] = pair.first;
            cj[count] = 0;
            ++count;
        }
        cholmod_sparse* Update_C = cholmod_triplet_to_sparse(ctri, 0, cm);
        //cholmod_solve()
        cholmod_sparse* Update_CP = cholmod_submatrix(Update_C, 
            (int*)cholesky_laplacian_factor->Perm, cholesky_laplacian_factor->n, NULL, -1, 1, 1, cm);
        // update
        cholmod_updown(1, Update_CP, cholesky_laplacian_factor, cm);

        count = 0;
        for (auto& pair : lap_map[id])
        {
            if (pair.first == id)
            {
                cx[count] = lamb[1] * normlizer[1];
            }
            else
            {
                cx[count] = pair.second * normlizer[1] * (ordinary2cone ? -1.0 : 1.0);
            }
            ci[count] = pair.first;
            cj[count] = 0;
            ++count;
        }
        Update_C = cholmod_triplet_to_sparse(ctri, 0, cm);
        //cholmod_solve()
        Update_CP = cholmod_submatrix(Update_C,
            (int*)cholesky_laplacian_factor->Perm, cholesky_laplacian_factor->n, NULL, -1, 1, 1, cm);
        // update
        cholmod_updown(0, Update_CP, cholesky_laplacian_factor, cm);

    }

    void IntConesMover::remove_zero_cones(bool isFinal)
    {
        timeFunc.begin("remove_zero_cones");
        if (isFinal)
        {
            std::vector<int> newConeList;
            for (size_t i = 0; i < coneList.size(); ++i) {
                if (coneInteger[coneList[i]] != 0) {
                    newConeList.push_back(coneList[i]);
                }
                else
                {
                    coneStatus[coneList[i]] = 1;
                    coneInteger[coneList[i]] = INT_MAX;
                }
            }
            coneList = std::move(newConeList);
        }
        else
        {
            int nzc = non_zero_cones();
            double rate = 20;
            int coneSize = coneList.size();
            int remove_num = std::min(coneSize - int(rate * nzc), coneSize - nzc - gurobi_MaxVarNum);
            if (remove_num > 0)
            {
                std::vector<int> newConeList;
                for (size_t i = 0; i < coneList.size(); ++i)
                {
                    if (coneInteger[coneList[i]] != 0 || remove_num <= 0)
                    {
                        newConeList.push_back(coneList[i]);
                    }
                    else
                    {
                        coneStatus[coneList[i]] = 1;
                        coneInteger[coneList[i]] = INT_MAX;
                        --remove_num;
                    }
                }
                coneList = std::move(newConeList);
            }
        }
        timeFunc.end("remove_zero_cones");
    }

    int IntConesMover::Calc_Gradient(int id, double& value)
    {
        std::vector<OneRing> one_ring;
        one_ring.clear();
        auto vh = mesh.vertex_handle(id);
        for (auto vv : mesh.vv_range(vh))
        {
            OneRing temp_one_ring(vv.idx(), coneStatus[vv.idx()], mesh.point(vv) - mesh.point(vh)
                , -(u[vv.idx()] - u[vh.idx()]) * (h[vv.idx()] - h[vh.idx()]) / pow((mesh.point(vv) - mesh.point(vh)).norm(), 2), 0.0);
            //dprint(vv.idx(), u[vv.idx()] - u[vh.idx()], h[vv.idx()] - h[vh.idx()]);
            //OneRing temp_one_ring(vv.idx(), coneStatus[vv.idx()], mesh.point(vv) - mesh.point(vh)
            //    , -(h[vv.idx()] - h[vh.idx()]) / (mesh.point(vv) - mesh.point(vh)).norm(), 0.0);
            one_ring.push_back(temp_one_ring);
        }
        //exit(0);
        for (size_t i = 0; i < one_ring.size(); i++)
        {
            for (size_t j = 0; j < one_ring.size(); j++)
            {
                one_ring[j].value += (one_ring[i].vec | one_ring[j].vec) * one_ring[i].u / (one_ring[j].vec.norm() * one_ring[i].vec.norm());
            }
        }
        std::sort(one_ring.begin(), one_ring.end(), [](OneRing x, OneRing y) -> bool {
            return x.value > y.value;
            });
        for (size_t i = 0; i < one_ring.size(); i++)
        {
#if COULD_MOVE_TO_CONES
            if ((!mesh.is_boundary(mesh.vertex_handle(one_ring[i].id))) && !is_restricted(one_ring[i].id))
#else
            if (one_ring[i].is_cone > 0 && (!mesh.is_boundary(mesh.vertex_handle(one_ring[i].id))) && !is_restricted(one_ring[i].id))
#endif
            {
                double factor = (one_ring[i].value - one_ring[one_ring.size() - 1].value) / one_ring[i].value;
                //if (factor < move_para || one_ring[i].id == 0)
                if (factor < move_para)
                {
                    return -1;
                    value = 0;
                }
                else
                {
                    value = one_ring[i].value;
                    return one_ring[i].id;
                }
            }
        }
        return -1;
    }

    void IntConesMover::pipeline()
    {
        //IterNum = 1;
        updateStat = no_cone;
        /*std::vector<double> distortion_recorder;
        std::vector<int> conenum_recorder;
        std::vector<double> compt_time_recorder;*/

        updateStatus ussss = adding;
        int prev_cone_num = 0;
#if pipeline_data
        std::string scalar_sequence = global_dir + "video/scalar.txt";
        std::ofstream scalar_sequence_writer;
        scalar_sequence_writer.open(scalar_sequence);
        auto write_pipeline_data = [&]()
            {
                scalar_sequence_writer << current_iteration_times << " " << non_zero_cones() << " " <<
                    coneList.size() - non_zero_cones() << " " << current_distortion <<
                    " " << timeFunc.timeMark["total"].second / 1000.0 << " ";

                std::string u_sequence = global_dir + "video/statistics/catu" + std::to_string(current_iteration_times) + ".txt";
                std::ofstream u_sequence_writer;
                u_sequence_writer.open(u_sequence);
                for (int i = 0; i < u.size(); ++i)
                {
                    u_sequence_writer << -u(i) << std::endl;
                }
                u_sequence_writer.close();

                std::string cone_sequence = global_dir + "video/statistics/catcone" + std::to_string(current_iteration_times) + ".txt";
                std::ofstream cone_sequence_writer;
                cone_sequence_writer.open(cone_sequence);
                for (int i = 0; i < coneList.size(); ++i)
                {
                    if (coneInteger[coneList[i]] != 0)
                    {
                        cone_sequence_writer << coneList[i] + 1 << " " << coneInteger[coneList[i]] * M_PI_2 << std::endl;
                    }
                    else
                    {
                        cone_sequence_writer << coneList[i] + 1 << " " << M_PI << std::endl;
                    }
                }
                cone_sequence_writer.close();
            };
#endif
        for (current_iteration_times = 0; current_iteration_times < iteration_times; ++current_iteration_times)
        {
            prev_cone_num = coneList.size();
            if (iteration_info)
            {
                dprint("\n\niter:", current_iteration_times);
            }
            if (current_iteration_times == 189)
            {
                int p = 0;
            }
            timeFunc.begin("total");
            updateStatus prev_stat = updateStat;
            switch (updateStat)
            {
            case MoveIntCones::no_cone:
            {
                if (iteration_info) { dprint("AddCones!"); }
                addCones(true);
            }                                             
                break;
            case MoveIntCones::adding:
            {
                if (iteration_info) { dprint("AddCones!"); }
                addCones(false);
            }
                break;
            case MoveIntCones::moving:
            {
                if (iteration_info) { dprint("MoveCones!"); }
                moveCones();
            }
                break;
            case MoveIntCones::removing:
            {
                if (iteration_info) { dprint("RemoveCones!"); }
                removeCones();
            }
                break;
            }
            if (current_iteration_times % 100 == 0)
            {
                //remove_zero_cones();
            }
            //coneManager.coneHistory.emplace_back(prev_stat, coneList);
            timeFunc.end("total");
            if (iteration_info)
            {
                dprint("#Cones:", coneList.size());
                dprint("current_distortion", current_energy);
            }
            if (updateStat == removing)
            {
                //break;
            }
#if pipeline_data
            write_pipeline_data();
            if (ussss == removing)
            {
                if (prev_cone_num == coneList.size())
                {
                    scalar_sequence_writer << 2 << std::endl;
                }
                else
                {
                    scalar_sequence_writer << 3 << std::endl;
                }
            }
            else
            {
                scalar_sequence_writer << ussss << std::endl;
            }
            ussss = updateStat;
#endif
            if (current_distortion < target_distortion && updateStat != moving)
            {
                //remove_zero_cones();
                break;
            }
            if (timeFunc.timeMark["total"].second > time_limit * 1000)
            {
                break;
            }
            /*distortion_recorder.push_back(current_distortion);
            conenum_recorder.push_back(non_zero_cones());
            compt_time_recorder.push_back(timeFunc.timeMark["total"].second);*/
            if (current_iteration_times == 150)
            {
                //break;
            }
            /*if (current_iteration_times == 0)
            {
                dprint("0: ", timeFunc.timeMark["total"].second, current_distortion, coneList.size(), non_zero_cones());
            }
            if (current_iteration_times == 50)
            {
                dprint("50: ", timeFunc.timeMark["total"].second, current_distortion, coneList.size(), non_zero_cones());
            }
            if (current_iteration_times == 100)
            {
                dprint("100: ", timeFunc.timeMark["total"].second, current_distortion, coneList.size(), non_zero_cones());
            }
            if (current_iteration_times == 150)
            {
                dprint("150: ", timeFunc.timeMark["total"].second, current_distortion, coneList.size(), non_zero_cones());
            }*/

        }
        dprint("main iteration complete!");

        timeFunc.begin("total");
        coneManager.clear();
        prev_cone_num = coneList.size();
        removeCones(true);
        remove_zero_cones(true);
#if pipeline_data
        ++current_iteration_times;
        write_pipeline_data();
        if (prev_cone_num == coneList.size())
        {
            scalar_sequence_writer << 2 << std::endl;
        }
        else
        {
            scalar_sequence_writer << 3 << std::endl;
        }
#endif
        updateStat = moving;
        while (updateStat == moving)
        {
            moveCones();
#if pipeline_data
            ++current_iteration_times;
            write_pipeline_data();
            scalar_sequence_writer << 2 << std::endl;
#endif
            if (current_distortion < target_distortion)
            {
                //break;
            }
            /*distortion_recorder.push_back(current_distortion);
            conenum_recorder.push_back(non_zero_cones());
            compt_time_recorder.push_back(timeFunc.timeMark["total"].second);*/
        }
        //remove_distortionUp_threshold = input_parameters["parameters"]["remove_distortionUp_threshold"].get<double>();
        prev_cone_num = coneList.size();
        removeCones(true);
#if pipeline_data
        ++current_iteration_times;
        write_pipeline_data();
        if (prev_cone_num == coneList.size())
        {
            scalar_sequence_writer << 2 << std::endl;
        }
        else
        {
            scalar_sequence_writer << 3 << std::endl;
        }
        scalar_sequence_writer.close();
#endif
        /*write_data_to_txt(distortion_recorder, std::string("C:\\Git Code\\MoveIntCones\\pdf\\13-pipeline\\distortion.txt"));
        write_data_to_txt(conenum_recorder, std::string("C:\\Git Code\\MoveIntCones\\pdf\\13-pipeline\\conenum.txt"));
        write_data_to_txt(compt_time_recorder, std::string("C:\\Git Code\\MoveIntCones\\pdf\\13-pipeline\\time.txt"));*/

        //scalar_sequence_writer.close();

        auto removeVal = [](std::vector<int>& vec, int val)
            {
                vec.erase(std::remove(vec.begin(), vec.end(), val), vec.end());
            };
        /*removeVal(coneList, 1339);
        removeVal(coneList, 1350);
        coneInteger[1339] = INT_MAX;
        coneInteger[1350] = INT_MAX;
        coneStatus[1339] = 1;
        coneStatus[1350] = 1;
        energycof->update(coneList, coneInteger, seamInt);
        energycof->calcEnergy(free_c, deltah);*/
        dprint("\n\n");
        dprint("Before HighGenus Constrainting:");
        dprint("Energy:", current_energy);
        dprintwithprecision(15, "Distortion:", current_distortion);

        timeFunc.begin("highgenus");
        if (is_highgenus)
        {
            dprintbug(false, "high genus code is not supported");
        }
        timeFunc.end("highgenus");
        timeFunc.end("total");


        dprint("\n\n");
        dprint("#Cones:", non_zero_cones());
        dprint("Energy:", current_energy);
        dprintwithprecision(15, "Distortion:", current_distortion);
        dprint("#Iterations: ", current_iteration_times);


        std::ofstream file_writer;
        file_writer.open("C:/Git Code/MoveIntCones/data.txt");
        for (auto& s : info_list)
        {
            file_writer << s.id << " " << s.time << " " 
                << s.iteration << " " << s.distortion << " " << s.coneSize << " " << s.addnum << std::endl;
        }
        file_writer.close();

        //write_info(global_dir + "info.txt");
        std::string out_name = obj_name;
        if (is_highgenus)
        {
            out_name = obj_name + "_cut";
        }
        write_info(global_dir + "results/" + out_name + "-info.txt");
        std::ifstream src(global_dir + "results/" + out_name + "-info.txt", std::ios::binary);
        dprintbug(src.is_open(), "src is not open");
        std::ofstream dst(global_dir + "info.txt", std::ios::binary);
        dprintbug(dst.is_open(), "dst is not open");
        dst << src.rdbuf(); // ͨ������������
        dprintbug(src.good() && dst.good(), "copy fail");
    }


    void IntConesMover::highgenus_input()
    {
        /*std::string config_dir = "C:\\Git Code\\MoveIntCones\\config.json";
        std::ifstream f(config_dir);
        json config = json::parse(f);

        setConesFromFile("C:\\Git Code\\High_Genus\\x64\\Release\\bumpy_torus-cones.txt", false);


        timeFunc.begin("highgenus");
        hgh.setConeInfo(vN, coneList, coneInteger);
        hgh.init();
        hgh.gurobiSolve(seamInt, u, current_distortion, current_energy);
        mesh = hgh.mesh;
        vN = mesh.n_vertices();
        dprintbug(u.size() == mesh.n_vertices(), "error in hgh");
        coneList = hgh.coneList;
        coneInteger = hgh.coneInteger;
        coneStatus.clear();
        timeFunc.end("highgenus");

        timeFunc.mark("highgenus");
        dprint("distortion:", current_distortion, current_energy);*/
    }

    void IntConesMover::setConesFromFile(std::string conetxt, bool updateEnergy)
    {
        std::ifstream file(conetxt);

        if (!file.is_open()) {
            std::cerr << "" << std::endl;
        }

        std::string line;
        while (std::getline(file, line)) {
            std::istringstream iss(line);
            int id;
            double val;

            if (iss >> id >> val) { 
                coneList.push_back(id-1);
                coneStatus[id-1] = 0;
                coneInteger[id-1] = std::round(val / M_PI_2);
            }
            else {
                std::cerr << "" << line << std::endl;
            }
        }
        file.close();
        if (updateEnergy)
        {
            updateEnergyAndVH(coneList, coneInteger);
            cholmod_dense* righthand;
            dprint("energy:", current_energy);
        }
        dprint("#Cones:", coneList.size());
    }

    void IntConesMover::get_u_and_cones(std::vector<double>& out_u, std::vector<std::pair<int, int>>& cones_id_and_angle, bool use_permutation)
    {
        out_u.resize(vN);
        cones_id_and_angle.resize(coneList.size());
        if (use_permutation)
        {
            for (int i = 0; i < vN; ++i)
            {
                out_u[i] = -u(i);
            }
            for (int i = 0; i < coneList.size(); ++i)
            {
                cones_id_and_angle[i] = std::pair<int, int>(coneList[i], coneInteger[coneList[i]]);
            }
        }
        else
        {
            for (int i = 0; i < vN; ++i)
            {
                out_u[i] = -u(i);
            }
            for (int i = 0; i < coneList.size(); ++i)
            {
                cones_id_and_angle[i] = std::pair<int, int>(coneList[i], coneInteger[coneList[i]]);
            }
        }
    }

    void IntConesMover::write_info(std::string path)
    {
        std::ofstream file_writer;
        file_writer.open(path);
        dprintbug(!file_writer.fail(), "fail to open " + path);
        file_writer << "obj: " << obj_name << std::endl;
        file_writer << "#V: " << vN << std::endl;
        file_writer << "#Iteration: " << current_iteration_times << std::endl;
        file_writer << "target distortion: " << target_distortion << std::endl;
        file_writer << "resulting distortion: " << current_distortion << std::endl;
        file_writer << "#Cones: " << non_zero_cones() << std::endl;

        file_writer << "\nTime Info: (ms)\n";
        file_writer << "init: " << timeFunc.mark("init") << std::endl;
        file_writer << "addCones: " << timeFunc.mark("addCones") << std::endl;
        file_writer << "moveCones: " << timeFunc.mark("moveCones") << std::endl;
        file_writer << "relocateCones: " << timeFunc.mark("relocateCones") << std::endl;
        file_writer << "removeCones: " << timeFunc.mark("removeCones") << std::endl;
        file_writer << "calcDistortion: " << timeFunc.mark("calcDistortion") << std::endl;
        file_writer << "searchVariableCones: " << timeFunc.mark("searchVariableCones") << std::endl;
        file_writer << "searchChangableCones: " << timeFunc.mark("searchChangableCones") << std::endl;
        file_writer << "updateCof: " << timeFunc.mark("updateCof") << std::endl;
        file_writer << "gurobiSolve: " << timeFunc.mark("gurobiSolve") << std::endl;
        file_writer << "updataUH: " << timeFunc.mark("updateUH") << std::endl;
        file_writer << "highgenus: " << timeFunc.mark("highgenus") << std::endl;
        file_writer << "total: " << timeFunc.mark("total") << std::endl;
        file_writer.close();
    }

    void IntConesMover::write_boundary_target(std::vector<std::pair<int, double>> conesbndtxt, std::string path)
    {
        OpenMesh::HPropHandleT<double> angle, cot;
        mesh.add_property(angle);
        mesh.add_property(cot);
        for (auto f : mesh.faces())
        {
            OpenMesh::HalfedgeHandle hh[3];
            OpenMesh::Vec3d vec[3];
            hh[0] = mesh.fh_begin(f).handle();
            hh[1] = mesh.next_halfedge_handle(hh[0]);
            hh[2] = mesh.prev_halfedge_handle(hh[0]);
            for (int i = 0; i < 3; ++i)
            {
                vec[i] = mesh.calc_edge_vector(hh[i]);
                vec[i].normalize_cond();
            }
            for (int i = 0; i < 3; ++i)
            {
                double a = acos(-vec[(i + 1) % 3] | vec[(i + 2) % 3]);
                mesh.property(angle, hh[i]) = a;
                a = 0.5 / tan(a);
                mesh.property(cot, hh[i]) = a;
                if (isnan(a) || isinf(a))
                {
                    dprint("nan or inf");
                    exit(0);
                }
            }
        }
        typedef std::vector<Eigen::Triplet<double>> vectri;
        vectri trip;
        for (auto face : mesh.faces())
        {
            OpenMesh::HalfedgeHandle hh;
            hh = mesh.fh_begin(face).handle();
            int v[3] = { mesh.from_vertex_handle(hh).idx(),mesh.to_vertex_handle(hh).idx(),
                mesh.from_vertex_handle(mesh.prev_halfedge_handle(hh)).idx() };
            double a[3] = { mesh.property(cot,mesh.next_halfedge_handle(hh)),mesh.property(cot,mesh.prev_halfedge_handle(hh)),
                mesh.property(cot,hh) };
            trip.emplace_back(v[0], v[0], a[1] + a[2]);
            trip.emplace_back(v[0], v[1], -a[2]);
            trip.emplace_back(v[0], v[2], -a[1]);
            trip.emplace_back(v[1], v[1], a[2] + a[0]);
            trip.emplace_back(v[1], v[2], -a[0]);
            trip.emplace_back(v[1], v[0], -a[2]);
            trip.emplace_back(v[2], v[2], a[0] + a[1]);
            trip.emplace_back(v[2], v[0], -a[1]);
            trip.emplace_back(v[2], v[1], -a[0]);
        }
        mesh.remove_property(cot);
        mesh.remove_property(angle);

        ColMajorSparseMatrix LL;
        LL.resize(vN, vN);
        LL.setFromTriplets(trip.begin(), trip.end());

        MeshTopo topo(mesh);
        std::vector<double> vgc;
        vertGauss(mesh.points(), topo, vgc);
        Eigen::VectorXd kori(vgc.size());
        for (int i = 0; i < vgc.size(); ++i)
        {
            kori(i) = vgc[i];
        }
        VectorXd ktar = kori - LL * u;
        for (auto vertex : mesh.vertices())
        {
            if (mesh.is_boundary(vertex))
            {
                conesbndtxt.emplace_back(vertex.idx() + 1, ktar(vertex.idx()));
            }
        }
        write_data_to_txt(conesbndtxt, path);
    }

    void IntConesMover::write_u_and_cones(std::string path)
    {
        if (is_highgenus)
        {
            path = path + "_cut";
        }
        std::vector<double> out_u;
        std::vector<std::pair<int, int>> cones_id_and_angle;
        get_u_and_cones(out_u, cones_id_and_angle);
        write_data_to_txt(out_u, path + "-u.txt");
        std::vector<std::pair<int, double>> cian;
        for (auto& pair : cones_id_and_angle)
        {
            cian.emplace_back(pair.first + 1, pair.second * M_PI_2);
        }
        if (is_highgenus)
        {
            write_boundary_target(cian, path + "-cones_bnd.txt");
        }
        write_data_to_txt(cian, path + "-cones.txt");
        /*std::vector<double> angles;
        angles.assign(vN, 0);
        for (auto& pair : cones_id_and_angle)
        {
            angles[pair.first] = pair.second * M_PI_2;
        }
        write_data_to_txt(angles, path + "-cones.txt");*/

        return;
        std::string int_file = global_dir + "data/" + obj_name + "_int.txt";
        std::string bnd_file = global_dir + "data/" + obj_name + "_bnd.txt";
        std::vector<int> mesh2int; mesh2int.assign(vN, -1);
        std::vector<int> mesh2bnd; mesh2bnd.assign(vN, -1);
        int bc = 0, ic = 0;
        for (auto v : mesh.vertices())
        {
            if (v.is_boundary())
            {
                mesh2bnd[v.idx()] = bc++;
            }
            else
            {
                mesh2int[v.idx()] = ic++;
            }
        }
        write_data_to_txt(mesh2int, int_file);
        write_data_to_txt(mesh2bnd, bnd_file);

        if (is_highgenus)
        {

            std::string cut_file = global_dir + "data/" + obj_name + "_cut.txt";
            std::vector<int> tar2src;
            read_data_from_txt(tar2src, cut_file);
            std::vector<std::vector<std::pair<int, double>>> pairs;
            pairs.resize(vN);
            for (int i = 0; i < vN; ++i)
            {
                for (int j = i + 1; j < vN; ++j)
                {
                    if (tar2src[i] == tar2src[j])
                    {
                        pairs[i].emplace_back(i, out_u[i]);
                        pairs[i].emplace_back(j, out_u[j]);
                    }
                }
            }
            double sum = 0;
            for (int i = 0; i < vN; ++i)
            {
                if (pairs[i].size() != 0)
                {
                    dprint(i, pairs[i][0].first, pairs[i][0].second, pairs[i][1].first, pairs[i][1].second);
                    double dif = pairs[i][0].second - pairs[i][1].second;
                    sum += dif * dif;
                }
            }
            dprint("sum", sum);
        }
    }

    void IntConesMover::printSparseMatrix(cholmod_sparse* sm, std::string info)
    {
        int* p = (int*)sm->p;
        int* i = (int*)sm->i;
        double* x = (double*)sm->x;
        int ncol = sm->ncol;
        int nzmax = sm->nzmax;
        dprint("\n\n");
        dprint(info);
        dprint("ncol:", ncol);
        dprint("nzmax:", nzmax);
        std::cout << "p: ";
        for (int ii = 0; ii <= ncol; ++ii)
        {
            std::cout << p[ii] << ", ";
        }
        std::cout << "\ni: ";
        for (int ii = 0; ii < nzmax; ++ii)
        {
            std::cout << i[ii] << ", ";
        }
        std::cout << "\nx: ";
        for (int ii = 0; ii < nzmax; ++ii)
        {
            std::cout << x[ii] << ", ";
        }
    }

    void IntConesMover::printFactorL(cholmod_factor* factor, std::string info)
    {
        if (factor->is_super)
        {
            int nsuper = factor->nsuper;
            int xsize = factor->xsize;
            int ssize = factor->ssize;
            int* super = (int*)factor->super;
            int* pi = (int*)factor->pi;
            int* px = (int*)factor->px;
            int* s = (int*)factor->s;
            double* x = (double*)factor->x;
            dprint("\n\n");
            dprint(info);
            dprint("nsuper: ", nsuper);
            dprint("xsize: ", xsize);
            dprint("ssize: ", ssize);
            std::cout << "super: ";
            for (int i = 0; i <= nsuper; ++i)
            {
                std::cout << super[i] << ",";
            }
            std::cout << "\npi: ";
            for (int i = 0; i <= nsuper; ++i)
            {
                std::cout << pi[i] << ",";
            }
            std::cout << "\npx: ";
            for (int i = 0; i <= nsuper; ++i)
            {
                std::cout << px[i] << ",";
            }
            std::cout << "\ns: ";
            for (int i = 0; i < ssize; ++i)
            {
                std::cout << s[i] << ",";
            }
            std::cout << "\nx: ";
            for (int i = 0; i < xsize; ++i)
            {
                std::cout << x[i] << ",";
            }
        }
        else
        {
            int* p = (int*)factor->p;
            int* i = (int*)factor->i;
            double* x = (double*)factor->x;
            int* nz = (int*)factor->nz;
            int* perm = (int*)factor->Perm;
            int n = factor->n;
            int nzmax = factor->nzmax;
            dprint("\n\n");
            dprint(info);
            dprint("n:", n);
            dprint("nzmax:", nzmax);
            std::cout << "p: ";
            for (int ii = 0; ii <= n; ++ii)
            {
                std::cout << p[ii] << ", ";
            }
            std::cout << "\ni: ";
            for (int ii = 0; ii < nzmax; ++ii)
            {
                std::cout << i[ii] << ", ";
            }
            std::cout << "\nx: ";
            for (int ii = 0; ii < nzmax; ++ii)
            {
                std::cout << x[ii] << ", ";
            }
            std::cout << "\nPerm";
            for (int ii = 0; ii < n; ++ii)
            {
                std::cout << perm[ii] << ", ";
            }
            std::cout << "\nnz";
            for (int ii = 0; ii < n; ++ii)
            {
                std::cout << nz[ii] << ", ";
            }
        }
        if (factor->is_ll)
        {
            dprint("\nllt");
        }
        else
        {
            dprint("\nldlt");
        }
    }

    void IntConesMover::cholmod_sparse_to_eigen_matrix(cholmod_sparse* sm, MatrixXd& m)
    {
        int* p = (int*)sm->p;
        int* i = (int*)sm->i;
        double* x = (double*)sm->x;
        int ncol = sm->ncol;
        int nzmax = sm->nzmax;
        m.resize(ncol, ncol);
        m.setZero();
        for (int col = 0; col < ncol; ++col)
        {
            for (int ii = p[col]; ii < p[col + 1]; ++ii)
            {
                m(i[ii], col) = x[ii];
            }
        }
    }

    void IntConesMover::cholmod_factor_to_eigen_matrix(cholmod_factor* factor, MatrixXd& l, MatrixXd& d)
    {
        if (factor->super)
        {
            int nsuper = factor->nsuper;
            int xsize = factor->xsize;
            int ssize = factor->ssize;
            int* super = (int*)factor->super;
            int* pi = (int*)factor->pi;
            int* px = (int*)factor->px;
            int* s = (int*)factor->s;
            double* x = (double*)factor->x;
            dprint("cholmod_sparse_to_eigen_matrix to be done");
            exit(0);
        }
        else
        {
            int* p = (int*)factor->p;
            int* i = (int*)factor->i;
            double* x = (double*)factor->x;
            int* nz = (int*)factor->nz;
            int n = factor->n;
            int nzmax = factor->nzmax;
            if (factor->is_ll)
            {
                l.resize(n, n);
                l.setZero();
                for (int col = 0; col < n; ++col)
                {
                    for (int ii = p[col]; ii < p[col + 1]; ++ii)
                    {
                        l(i[ii], col) = x[ii];
                    }
                }
                d.resize(n, n);
                d.setZero();
                for (int col = 0; col < n; ++col)
                {
                    for (int row = col + 1; row < n; ++row)
                    {
                        l(row, col) /= l(col, col);
                    }
                    d(col, col) = l(col, col) * l(col, col);
                    l(col, col) = 1.0;
                }
            }
            else
            {
                l.resize(n, n);
                l.setZero();
                for (int col = 0; col < n; ++col)
                {
                    for (int ii = p[col]; ii < p[col] + nz[col]; ++ii)
                    {
                        l(i[ii], col) = x[ii];
                    }
                }
                d.resize(n, n);
                d.setZero();
                for (int col = 0; col < n; ++col)
                {
                    d(col, col) = l(col, col);
                    l(col, col) = 1.0;
                }
            }
        }
    }

    void IntConesMover::printEigenMatrix(MatrixXd& m, std::string info)
    {
        dprint("\n\n");
        dprint(info);
        for (int i = 0; i < m.rows(); ++i)
        {
            std::cout << i << ": ";
            for (int j = 0; j < m.cols(); ++j)
            {
                std::cout << m(i, j) << ",\t";
            }
            dprint();
        }
    }

    void IntConesMover::printcholmodVec(cholmod_dense* vec, std::string info)
    {
        dprint("\n\n");
        dprint(info);
        int nrow = vec->nrow;
        double* x = (double*)vec->x;
        dprint("nrow: ", nrow);
        for (int i = 0; i < nrow; ++i)
        {
            std::cout << x[i] << ", ";
        }
        dprint();
    }


    void ZeroGenus::init()
    {
        cm = &common;
        cholmod_start(cm);
        MeshTopo topo(mesh);
        //-----------------------   area matrix, curvature vector ---------------------------------- 
        vertArea(mesh.points(), topo, vector_area);
        vN = vector_area.size();
        if (vN > 60000)
        {
            move_para = -100;
        }
        if (target_distortion <= 0.1)
        {
            iteration_times = std::min(1000, iteration_times);
        }
        //vector_area.assign(vN, 1.0);
        double area_sum = std::accumulate(vector_area.begin(), vector_area.end(), 0.0);
        for (int i = 0; i < vN; ++i)
        {
            vector_area[i] /= area_sum;
        }
        vertGauss(mesh.points(), topo, vector_gauss_curvature);

        /*std::string rr("C:\\Git Code\\MoveIntCones\\data.txt");
        std::vector<std::pair<int, double>> data1;
        for (auto v : mesh.vertices())
        {
            data1.emplace_back(v.is_boundary() ? 0 : 1, vector_gauss_curvature[v.idx()]);
        }
        write_data_to_txt(data1, rr);
        exit(0);*/

        cholmod_triplet* ctri;
        ctri = cholmod_allocate_triplet(vN, vN, vN, 0, CHOLMOD_REAL, cm);
        ctri->nnz = vN;
        auto ci = (int*)ctri->i;
        auto cj = (int*)ctri->j;
        auto cx = (double*)ctri->x;
        gauss_curvature = cholmod_ones(vN, 1, CHOLMOD_REAL, cm);
        area = cholmod_ones(vN, 1, CHOLMOD_REAL, cm);
        double* gauss_curvature_x = (double*)gauss_curvature->x;
        double* area_x = (double*)area->x;
        for (int i = 0; i < vN; i++)
        {
            gauss_curvature_x[i] = vector_gauss_curvature[i];
            area_x[i] = vector_area[i];
            ci[i] = i;
            cj[i] = i;
            cx[i] = area_sum / vector_area[i];
        }
        ctri->stype = 1;
        //A_inverse = cholmod_triplet_to_sparse(ctri, 0, cm);
        //-----------------------   area matrix, curvature vector ---------------------------------- 


        //set special_v;
        std::vector<std::pair<int, double>> ordered_curvature;
        ordered_curvature.reserve(vN);
        for (int i = 0; i < vector_gauss_curvature.size(); ++i)
        {
            ordered_curvature.emplace_back(i, fabs(vector_gauss_curvature[i]));
        }
        std::sort(ordered_curvature.begin(), ordered_curvature.end(),
            [&](std::pair<int, double> a, std::pair<int, double> b) {return a.second < b.second; });
        for (auto oc : ordered_curvature)
        {
            //if (!ht_flag[oc.first])
            if (!mesh.is_boundary(mesh.vertex_handle(oc.first)))
            {
                special_v = oc.first;
                break;
            }
        }
        restricted_vertices.clear();
        if (has_boundary)
        {
            special_v = -1;
        }
        else
        {
            restricted_vertices.push_back(special_v);
        }
        boundary_2ring_flag.assign(vN, 0);
        //set special_v

        //-----------------------   laplace matrix ----------------------------------  
        std::vector<OpenMesh::Vec3d> f2a, f2cot;
        faceAngle(mesh.points(), topo, f2a);

        f2cot.assign(f2a.size(), OpenMesh::Vec3d(0));
        for (int i = 0; i < f2a.size(); ++i)
        {
            f2cot[i][0] = 0.5 / tan(f2a[i][0]);
            f2cot[i][1] = 0.5 / tan(f2a[i][1]);
            f2cot[i][2] = 0.5 / tan(f2a[i][2]);
            for (int j = 0; j < 3; ++j)
            {
                if (isnan(f2cot[i][j]) || isinf(f2cot[i][j]))
                {
                    dprint("nan or inf");
                    exit(0);
                }
            }
            /*for (int j = 0; j < 3; ++j)
            {
                if (fabs(f2a[i][j] - M_PI_2) < 1e-8)
                {
                    f2cot[i][j] = 0;
                }
                else
                {
                    f2cot[i][j] = 0.5 / tan(f2a[i][j]);
                }
            }*/
        }
        //int N = area.size();
        boundary_flag.assign(vN, 0);
        boundary_vertices.clear();
        for (auto vv : mesh.vertices())
        {
            if (mesh.is_boundary(vv))
            {
                boundary_vertices.push_back(vv.idx());
                boundary_flag[vv.idx()] = 1;
                has_boundary = true;
            }
        }

        lap_map.resize(vN);
        for (int i = 0; i < vN; ++i)
        {
            lap_map[i].insert(std::pair<int, double>(i, 0.0));
            for (auto vv : mesh.vv_range(mesh.vertex_handle(i)))
            {
                lap_map[i].insert(std::pair<int, double>(vv.idx(), 0.0));
            }
        }

        std::vector<Tri> trips;
#if bcodes
        auto emplace_back = [&](int i, int j, double data)
            {
                if (has_boundary)
                {
                    if (boundary_flag[i] == 0 && boundary_flag[j] == 0 && i >= j)
                    {
                        trips.emplace_back(i, j, data);
                    }
                }
                else
                {
                    if (i != special_v && j != special_v && i >= j)
                    {
                        trips.emplace_back(i, j, data);
                    }
                }
                lap_map[i][j] += data;
            };
        for (int i = 0; i < f2a.size(); ++i)
        {
            emplace_back(topo.f2v[i][0], topo.f2v[i][0], f2cot[i][1] + f2cot[i][2]);
            emplace_back(topo.f2v[i][1], topo.f2v[i][1], f2cot[i][0] + f2cot[i][2]);
            emplace_back(topo.f2v[i][2], topo.f2v[i][2], f2cot[i][0] + f2cot[i][1]);
            emplace_back(topo.f2v[i][0], topo.f2v[i][1], -f2cot[i][2]);
            emplace_back(topo.f2v[i][1], topo.f2v[i][0], -f2cot[i][2]);
            emplace_back(topo.f2v[i][1], topo.f2v[i][2], -f2cot[i][0]);
            emplace_back(topo.f2v[i][2], topo.f2v[i][1], -f2cot[i][0]);
            emplace_back(topo.f2v[i][2], topo.f2v[i][0], -f2cot[i][1]);
            emplace_back(topo.f2v[i][0], topo.f2v[i][2], -f2cot[i][1]);
        }
        if (has_boundary)
        {
            std::for_each(boundary_vertices.begin(), boundary_vertices.end(),
                [&](int id) {trips.emplace_back(id, id, 1.0); });
        }
        else
        {
            trips.emplace_back(special_v, special_v, 1.0);
        }

#else
        auto multip = [&](int i, int j) {
            return (i == special_v || j == special_v || i > j) ? 0.0 : 1.0;
            };
        for (int i = 0; i < f2a.size(); ++i)
        {
            trips.emplace_back(topo.f2v[i][0], topo.f2v[i][0], (f2cot[i][1] + f2cot[i][2]) * multip(topo.f2v[i][0], topo.f2v[i][0]));
            trips.emplace_back(topo.f2v[i][1], topo.f2v[i][1], (f2cot[i][0] + f2cot[i][2]) * multip(topo.f2v[i][1], topo.f2v[i][1]));
            trips.emplace_back(topo.f2v[i][2], topo.f2v[i][2], (f2cot[i][0] + f2cot[i][1]) * multip(topo.f2v[i][2], topo.f2v[i][2]));
            trips.emplace_back(topo.f2v[i][0], topo.f2v[i][1], -f2cot[i][2] * multip(topo.f2v[i][0], topo.f2v[i][1]));
            trips.emplace_back(topo.f2v[i][1], topo.f2v[i][0], -f2cot[i][2] * multip(topo.f2v[i][1], topo.f2v[i][0]));
            trips.emplace_back(topo.f2v[i][1], topo.f2v[i][2], -f2cot[i][0] * multip(topo.f2v[i][1], topo.f2v[i][2]));
            trips.emplace_back(topo.f2v[i][2], topo.f2v[i][1], -f2cot[i][0] * multip(topo.f2v[i][2], topo.f2v[i][1]));
            trips.emplace_back(topo.f2v[i][2], topo.f2v[i][0], -f2cot[i][1] * multip(topo.f2v[i][2], topo.f2v[i][0]));
            trips.emplace_back(topo.f2v[i][0], topo.f2v[i][2], -f2cot[i][1] * multip(topo.f2v[i][0], topo.f2v[i][2]));
        }
        trips.emplace_back(special_v, special_v, 1);
#endif
        cholmod_free_triplet(&ctri, cm);
        ctri = cholmod_allocate_triplet(vN, vN, trips.size(), 0, CHOLMOD_REAL, cm);
        ctri->nnz = trips.size();

        /*eigen_laplacian.resize(vN, vN);
        eigen_laplacian.setZero();
        for (int i = 0; i < f2a.size(); ++i)
        {
            eigen_laplacian(topo.f2v[i][0], topo.f2v[i][0]) += (f2cot[i][1] + f2cot[i][2]);
            eigen_laplacian(topo.f2v[i][1], topo.f2v[i][1]) += (f2cot[i][0] + f2cot[i][2]);
            eigen_laplacian(topo.f2v[i][2], topo.f2v[i][2]) += (f2cot[i][0] + f2cot[i][1]);
            eigen_laplacian(topo.f2v[i][0], topo.f2v[i][1]) += -f2cot[i][2];
            eigen_laplacian(topo.f2v[i][1], topo.f2v[i][0]) += -f2cot[i][2];
            eigen_laplacian(topo.f2v[i][1], topo.f2v[i][2]) += -f2cot[i][0];
            eigen_laplacian(topo.f2v[i][2], topo.f2v[i][1]) += -f2cot[i][0];
            eigen_laplacian(topo.f2v[i][2], topo.f2v[i][0]) += -f2cot[i][1];
            eigen_laplacian(topo.f2v[i][0], topo.f2v[i][2]) += -f2cot[i][1];
        }*/
        //printEigenMatrix(eigen_laplacian, "eigen_laplacian");

        ci = (int*)ctri->i;
        cj = (int*)ctri->j;
        cx = (double*)ctri->x;

        for (size_t i = 0; i < trips.size(); i++)
        {
            ci[i] = trips[i].i;
            cj[i] = trips[i].j;
            cx[i] = trips[i].x;
        }
        ctri->stype = 1;
        laplacian = cholmod_triplet_to_sparse(ctri, 0, cm);
        //printSparseMatrixEigenStyle(laplacian, "laplacian");
        laplacian_factor = cholmod_analyze(laplacian, cm);
        cholmod_factorize(laplacian, laplacian_factor, cm);
        //cholesky_laplacian_factor = cholmod_copy_factor(laplacian_factor, cm);
        //printFactorEigenStyle(laplacian_factor, "laplacian_factor");
        //chofactorL = cholmod_analyze(choB, cm);
        //cholmod_factorize(choB, chofactorL, cm);

        //-----------------------   laplace matrix ----------------------------------  



        coneStatus.assign(vN, 1);
        //kBound.first = -1; kBound.second = 1;
        //k.assign(vN, 0);
        ksum = 8 - 8 * gN;
        u.resize(vN);
        h.resize(vN);
        coneInteger.assign(vN, INT_MAX);
        current_energy = DBL_MAX;
        prev_energy = DBL_MAX;
        updateStat = updateStatus::no_cone;
        cholmod_free_triplet(&ctri, cm);

        coneInteger.resize(vN, INT_MAX);
        free_c = 0;
        coneManager = ConeManager(vN);

        energycof = new ZeroEnergyCof();
        energycof->initialize(laplacian_factor, cm, gauss_curvature, area, vN, special_v, timeFunc);

        ach.gurobi_MaxVarNum = gurobi_MaxVarNum;
        ach.target_distortion = target_distortion;
    }

    void ZeroGenus::gurobiSolve(std::vector<int>& cl, int target_sum, bool has_constraint, std::vector<int>& integers)
    {
        double time_res = 1;
        timeFunc.begin("gurobiSolve");
        if (has_boundary)
        {
            GRBEnv env;
            GRBModel model(env);
            const int uk = cl.size();

            GRBQuadExpr objective = 0;

            std::vector<GRBVar> gurobi_k;
            gurobi_k.reserve(uk);
            for (int i = 0; i < uk; ++i)
            {
                gurobi_k.push_back(model.addVar(integer_bound.first, integer_bound.second, 0.0, GRB_INTEGER,
                    "k_" + std::to_string(cl[i])));
            }

            objective += energycof->constCof;
            for (int i = 0; i < uk; ++i) { objective += energycof->kCof(i) * gurobi_k[i]; }
            for (int i = 0; i < uk; ++i) { for (int j = 0; j < uk; ++j) { objective += gurobi_k[i] * energycof->kCofk(i, j) * gurobi_k[j]; } }
            if (current_distortion < 2.0 * target_distortion && non_zero_cones() > gurobi_MaxVarNum)
            {
                for (int i = 0; i < uk; ++i) { objective += current_distortion * cone_num_penalty * gurobi_k[i] * gurobi_k[i]; }
            }
            model.setObjective(objective, GRB_MINIMIZE);

            model.set(GRB_IntParam_OutputFlag, gurobi_log);       
            model.set(GRB_DoubleParam_TimeLimit, time_res);     
            model.set(GRB_DoubleParam_MIPGap, 1e-4);     
            model.set(GRB_IntParam_NonConvex, 0);
            //model.set(GRB_DoubleParam_Heuristics, 0.5);
            //model.set(GRB_IntParam_Presolve, 1);
            //model.set(GRB_IntParam_Method, 0);

            for (size_t i = 0; i < uk; ++i) {
                gurobi_k[i].set(GRB_DoubleAttr_Start, coneInteger[cl[i]]);
            }
            model.update();
            model.optimize();

            double distor = 0;
            if (model.get(GRB_IntAttr_Status) == GRB_OPTIMAL
                || (model.get(GRB_IntAttr_Status) == GRB_TIME_LIMIT && model.get(GRB_IntAttr_SolCount) > 0)) {
                distor = std::sqrt(model.get(GRB_DoubleAttr_ObjVal));
                if (iteration_info)
                {
                    dprint("Optimal solution found!\nObjective value: ", distor);
                }
                if (has_constraint)
                {
                    for (int i = 0; i < uk; ++i)
                    {
                        coneInteger[cl[i]] = static_cast<int>(std::round(gurobi_k[i].get(GRB_DoubleAttr_X)));
                    }
                }
                else
                {
                    integers.assign(vN, INT_MAX);
                    for (int i = 0; i < uk; ++i)
                    {
                        integers[cl[i]] = static_cast<int>(std::round(gurobi_k[i].get(GRB_DoubleAttr_X)));
                    }
                }
                free_c = 0;
            }
            else {
                std::cout << "No optimal solution found. Status: "
                    << model.get(GRB_IntAttr_Status) << std::endl;
                exit(0);
            }
        }
        else
        {
            GRBEnv env;
            GRBModel model(env);
            const int uc = 1;
            const int uk = cl.size();
            std::vector<GRBVar> gurobi_c;
            gurobi_c.reserve(uc);
            for (int i = 0; i < uc; ++i)
            {
                gurobi_c.push_back(model.addVar(-GRB_INFINITY, GRB_INFINITY, 0, GRB_CONTINUOUS, "c_" + std::to_string(i)));
            }

            GRBQuadExpr objective = 0;

            std::vector<GRBVar> gurobi_k;
            gurobi_k.reserve(uk);
            for (int i = 0; i < uk; ++i)
            {
                gurobi_k.push_back(model.addVar(integer_bound.first, integer_bound.second, 0.0, GRB_INTEGER,
                    "k_" + std::to_string(cl[i])));
            }

            if (has_constraint)
            {
                GRBLinExpr integer_sum = 0;
                for (int i = 0; i < uk; ++i)
                {
                    integer_sum += gurobi_k[i];
                }
                model.addConstr(integer_sum == target_sum);
            }

            objective += energycof->constCof;
            for (int i = 0; i < uk; ++i) { objective += energycof->kCof(i) * gurobi_k[i]; }
            objective += energycof->cCof * gurobi_c[0];
            for (int i = 0; i < uk; ++i) { for (int j = 0; j < uk; ++j) { objective += gurobi_k[i] * energycof->kCofk(i, j) * gurobi_k[j]; } }
            for (int i = 0; i < uk; ++i) { objective += gurobi_c[0] * energycof->cCofk(i) * gurobi_k[i]; }
            objective += gurobi_c[0] * energycof->cCofc * gurobi_c[0];
            if (current_distortion < 2.0 * target_distortion && non_zero_cones() > gurobi_MaxVarNum)
            {
                for (int i = 0; i < uk; ++i) { objective += current_distortion * cone_num_penalty * gurobi_k[i] * gurobi_k[i]; }
            }
            model.setObjective(objective, GRB_MINIMIZE);

            model.set(GRB_IntParam_OutputFlag, gurobi_log);       
            model.set(GRB_DoubleParam_TimeLimit, time_res);     
            model.set(GRB_DoubleParam_MIPGap, 1e-4);      
            model.set(GRB_IntParam_NonConvex, 0);
            //model.set(GRB_DoubleParam_Heuristics, 0.5);
            //model.set(GRB_IntParam_Presolve, 1);
            //model.set(GRB_IntParam_Method, 0);


            for (int i = 0; i < uc; ++i) {
                gurobi_c[i].set(GRB_DoubleAttr_Start, free_c);
            }
            for (size_t i = 0; i < uk; ++i) {
                gurobi_k[i].set(GRB_DoubleAttr_Start, coneInteger[cl[i]]);
            }
            model.update();
            model.optimize();

            double distor = 0;
            if (model.get(GRB_IntAttr_Status) == GRB_OPTIMAL
                || (model.get(GRB_IntAttr_Status) == GRB_TIME_LIMIT && model.get(GRB_IntAttr_SolCount) > 0)) {
                distor = std::sqrt(model.get(GRB_DoubleAttr_ObjVal));
                if (iteration_info)
                {
                    dprint("Optimal solution found!\nObjective value: ", distor);
                }
                if (has_constraint)
                {
                    for (int i = 0; i < uk; ++i)
                    {
                        coneInteger[cl[i]] = static_cast<int>(std::round(gurobi_k[i].get(GRB_DoubleAttr_X)));
                    }
                }
                else
                {
                    integers.assign(vN, INT_MAX);
                    for (int i = 0; i < uk; ++i)
                    {
                        integers[cl[i]] = static_cast<int>(std::round(gurobi_k[i].get(GRB_DoubleAttr_X)));
                    }
                }
                free_c = gurobi_c[0].get(GRB_DoubleAttr_X);
            }
            else {
                std::cout << "No optimal solution found. Status: "
                    << model.get(GRB_IntAttr_Status) << std::endl;
                exit(0);
            }
        }
        timeFunc.end("gurobiSolve");
    }

    void ZeroGenus::updateUH()
    {
        timeFunc.begin("updateUH");
        u.resize(vN);
        for (int i = 0; i < vN; ++i)
        {
            u(i) = energycof->alpha(i) + free_c;
        }
        current_distortion = 0;
        for (int i = 0; i < vN; ++i)
        {
            current_distortion += u(i) * u(i) * vector_area[i];
        }
        current_distortion = sqrt(current_distortion);
#if 1
        cholmod_dense* righthand1 = cholmod_zeros(vN, 1, CHOLMOD_REAL, cm);
        double* righthandx = (double*)righthand1->x;
        for (int i = 0; i < vN; ++i)
        {
            righthandx[i] = -2.0 * vector_area[i] * u(i);
        }
        for (auto v : mesh.vertices())
        {
            if (v.is_boundary())
            {
                righthandx[v.idx()] = 0;
            }
        }
        //righthandx[special_v] = 0;
        /*for (auto c : coneList)
        {
            righthandx[c] = 0;
        }*/
        auto righthand2 = cholmod_solve(CHOLMOD_A, laplacian_factor, righthand1, cm);
        righthandx = (double*)righthand2->x;
        h.resize(vN);
        for (int i = 0; i < vN; ++i)
        {
            h(i) = righthandx[i];
        }
        cholmod_free_dense(&righthand1, cm);
        cholmod_free_dense(&righthand2, cm);
#else
        for (int i = 0; i < vN; ++i)
        {
            h(i) = -2.0 * vector_area[i] * u(i);
        }
        int c = coneList[0];
        std::vector<int> ff;
        ff.assign(vN, 1);
        for (auto c : coneList)
        {
            //if (coneInteger[c] != 0)
            {
                ff[c] = 0;
                h(c) = 0;
            }
            /*for (auto vv : mesh.vv_range(mesh.vertex_handle(c)))
            {
                ff[vv.idx()] = 0;
                h(vv.idx()) = 0;
            }*/
            
        }

        typedef std::vector<Eigen::Triplet<double>> vectri;
        vectri tripConstraint;
        for (auto v : mesh.vertices())
        {
            for (auto voh : mesh.voh_ccw_range(v))
            {
                if (voh.face().idx() == -1)
                {
                    continue;
                }
                auto hh = voh;
                auto nh = hh.next();
                auto ph = hh.prev();
                OpenMesh::Vec3d he = mesh.calc_edge_vector(hh); he.normalize_cond();
                OpenMesh::Vec3d ne = mesh.calc_edge_vector(nh); ne.normalize_cond();
                OpenMesh::Vec3d pe = mesh.calc_edge_vector(ph); pe.normalize_cond();
                double a0 = acos(-he | pe);
                double a1 = acos(-he | ne);
                double a2 = acos(-pe | ne);
                double t1 = 0.5 / tan(a1);
                double t2 = 0.5 / tan(a2);
                if (ff[hh.from().idx()] && ff[hh.to().idx()])
                {
                    tripConstraint.emplace_back(hh.from().idx(), hh.to().idx(), -t2);
                }
                if (ff[ph.from().idx()] && ff[ph.to().idx()])
                {
                    tripConstraint.emplace_back(ph.to().idx(), ph.from().idx(), -t1);
                }
                if (ff[hh.from().idx()])
                {
                    tripConstraint.emplace_back(hh.from().idx(), hh.from().idx(), t1 + t2);
                }
            }
        }
        for (auto c : coneList)
        {
            //if (coneInteger[c] != 0)
                tripConstraint.emplace_back(c, c, 1.0);
            /*for (auto vv : mesh.vv_range(mesh.vertex_handle(c)))
            {
                tripConstraint.emplace_back(vv.idx(), vv.idx(), 1.0);
            }*/
        }

        ColMajorSparseMatrix constraint;
        Eigen::SimplicialLDLT<ColMajorSparseMatrix> constraintSolver;
        constraint.resize(vN, vN);
        constraint.setFromTriplets(tripConstraint.begin(), tripConstraint.end());
        constraintSolver.compute(constraint);
        h = constraintSolver.solve(h);
        static int rr = 0;
        ++rr;
        dprint("rr", rr);
#endif
        timeFunc.end("updateUH");
    }


}