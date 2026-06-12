//
// Isoline QoI for SPERR, ported from SZ3/QoZ (Created by Xin Liang on 03/23/2022).
// Preserves one or more isovalues: the decompressed data is never allowed to
// cross an isovalue relative to the original (no sign flips around the isoline).
//

#ifndef SZ_QOI_ISOLINE_HPP
#define SZ_QOI_ISOLINE_HPP

#include <algorithm>
#include <cmath>
#include <vector>
#include <string>
#include <iostream>
#include "QoI.hpp"

namespace QoZ {
    template<class T>
    class QoI_Isoline : public concepts::QoIInterface<T> {

    public:
        QoI_Isoline(std::vector<double> values, T global_eb) :
                global_eb(global_eb) {
            concepts::QoIInterface<T>::id = 4;
            isovalues.reserve(values.size());
            for(size_t i=0; i<values.size(); i++) isovalues.push_back((T)values[i]);
            if(isovalues.empty()) isovalues.push_back((T)0); // default: zero-crossing
            std::sort(isovalues.begin(), isovalues.end());
            std::cout << "isovalues: ";
            for(size_t i=0; i<isovalues.size(); i++){
                printf("%.20f ", (double) isovalues[i]);
            }
            std::cout << "\n";
        }

        // shrink the error bound near an isovalue so the decompressed value can't cross it
        T interpret_eb(T data) const {
            T eb = global_eb;
            if(isovalues.size() > 5){
                // binary search for the nearest isovalue(s)
                auto iter = std::lower_bound(isovalues.begin(), isovalues.end(), data);
                if(iter != isovalues.end()) eb = std::min(eb, (T)std::fabs(data - *iter));
                if(iter != isovalues.begin()) eb = std::min(eb, (T)std::fabs(data - *(iter - 1)));
            }
            else{
                for(size_t i=0; i<isovalues.size(); i++){
                    eb = std::min(eb, (T)std::fabs(data - isovalues[i]));
                }
            }
            return eb;
        }

        T interpret_eb(const T * data, size_t offset) {
            return interpret_eb(*data);
        }

        // violated if original and decompressed are on strictly opposite sides of an isovalue
        bool check_compliance(T data, T dec_data, bool verbose=false) const {
            if(isovalues.size() > 5){
                auto iter = std::lower_bound(isovalues.begin(), isovalues.end(), data);
                if(iter != isovalues.end() && (data - *iter)*(dec_data - *iter) < 0) return false;
                if(iter != isovalues.begin()){
                    if((data - *(iter - 1))*(dec_data - *(iter - 1)) < 0) return false;
                }
            }
            else{
                for(size_t i=0; i<isovalues.size(); i++){
                    if((data - isovalues[i])*(dec_data - isovalues[i]) < 0) return false;
                }
            }
            return true;
        }

        void update_tolerance(T data, T dec_data){}

        void precompress_block(){}

        void postcompress_block(){}

        void print(){}

        T get_global_eb() const { return global_eb; }

        void set_global_eb(T eb) {global_eb = eb;}

        void init(){}

        void set_dims(const std::vector<size_t>& new_dims){}

        double eval(T val) const{
            return 0; // isoline QoI is a constraint, not a scalar functional
        }

        std::string get_expression(const std::string var="x") const{
            return "isoline";
        }

        void pre_compute(const T * data){}

        void set_qoi_tolerance(double tol) {}

        double get_qoi_tolerance() {return 0;}

    private:
        std::vector<T> isovalues;
        T global_eb;
    };
}
#endif
