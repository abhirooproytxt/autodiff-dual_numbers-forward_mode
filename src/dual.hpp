#pragma once
#include<iostream>
#include<cmath>
#include<limits>

template<typename T>

class dual{
private:
    T val;
    T grad;

public:
    dual(T v, T d=0.0): val(v), grad(d) {}

    T getVal() const {return val;}
    T getGrad() const {return grad;}



    //Arithmetic (both operands are dual)

    dual operator + (const dual& n) const {
        return dual(val + n.val, grad + n.grad);
    }

    dual operator * (const dual& n) const {
        return dual(val*n.val, val*n.grad + grad*n.val);
    }

    dual operator - (const dual& n) const {
        return dual(val - n.val, grad - n.grad);
    }

    dual operator / (const dual& n) const {
        if (n.val == 0)
            throw std::domain_error("zero-division");
            return dual(val / n.val, (grad * n.val - val * n.grad) / (n.val * n.val));
    }



    //Arithmetic (combination of dual and scalar)
    dual operator + (T scalar) const {
        return dual(val + scalar, grad);
    }

    friend dual operator + (T scalar, const dual& n) {
        return dual(scalar + n.val, n.grad);
    }

    dual operator - (T scalar) const {
        return dual(val - scalar, grad);
    }

    friend dual operator - (T scalar, const dual& n) {
        return dual(scalar - n.val, n.grad);
    }

    dual operator * (T scalar) const {
        return dual(val * scalar, grad*scalar);
    }

    friend dual operator * (T scalar, const dual& n) {
        return dual(scalar * n.val, n.grad*scalar);
    }

    dual operator / (T scalar) const {
        if (scalar == 0)
            throw std::domain_error("zero-division");
        return dual(val / scalar, grad/scalar);
    }

    friend dual operator / (T scalar, const dual& n) {
        if (scalar == 0)
            throw std::domain_error("zero-division");
        return dual(scalar / n.val, (n.val - scalar * n.grad) / (n.val * n.val));
    }



    //Trigo
    friend dual sin(const dual& n){
        return dual(std::sin(n.val), std::cos(n.val)*n.grad);
    }
    friend dual cos(const dual& n){
        return dual(std::cos(n.val), -1*std::sin(n.val)*n.grad);
    }
    friend dual tan(const dual& n){
        return dual(std::tan(n.val), 1.0/(std::cos(n.val)*std::cos(n.val))*n.grad);
    }

    //Inverse trigo
    friend dual asin(const dual& n) {
        if (std::abs(n.val) < 1.0) 
            return dual(std::asin(n.val), n.grad / std::sqrt(1.0 - n.val * n.val));
        else if (std::abs(n.val) == 1.0) 
            return dual(std::asin(n.val), std::numeric_limits<T>::quiet_NaN());
        else 
            return dual(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN());
    }

    friend dual acos(const dual& n) {
        if (std::abs(n.val) < 1.0) 
            return dual(std::acos(n.val), -n.grad / std::sqrt(1.0 - n.val * n.val));
        else if (std::abs(n.val) == 1.0) 
            return dual(std::acos(n.val), std::numeric_limits<T>::quiet_NaN());
        else 
            return dual(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN());
    }

    friend dual atan(const dual& n) {
        return dual(std::atan(n.val), n.grad / (1.0 + n.val * n.val));
    }

    friend dual acot(const dual& n) {
        return dual(std::atan(1.0 / n.val), -n.grad / (1.0 + n.val * n.val));
    }

    friend dual asec(const dual& n) {
        if (std::abs(n.val) > 1.0) 
            return dual(std::acos(1.0 / n.val), n.grad / (std::abs(n.val) * std::sqrt(n.val * n.val - 1.0)));
        else if (std::abs(n.val) == 1.0) 
            return dual(std::acos(1.0 / n.val), std::numeric_limits<T>::quiet_NaN());
        else 
            return dual(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN());
    }

    friend dual acsc(const dual& n) {
        if (std::abs(n.val) > 1.0) 
            return dual(std::asin(1.0 / n.val), -n.grad / (std::abs(n.val) * std::sqrt(n.val * n.val - 1.0)));
        else if (std::abs(n.val) == 1.0) 
            return dual(std::asin(1.0 / n.val), std::numeric_limits<T>::quiet_NaN());
        else 
            return dual(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN());
    }



    //Others
    friend dual pow(const dual& n, T indx) {
        T base_pow = std::pow(n.val, indx);
        T base_pow_minus = std::pow(n.val, indx - 1);
        return dual(base_pow, indx * base_pow_minus * n.grad);
    }

    friend dual pow(const dual& base, const dual& exp)
    {
        if (base.val <= T(0))
            throw std::domain_error("pow(dual,dual): base must be > 0");

        T val = std::pow(base.val, exp.val);
        T lnb = std::log(base.val);
        T grad = val * (exp.grad * lnb                      
            + exp.val * base.grad / base.val);

        return dual(val, grad);
    }

    friend dual exp(const dual& n) {
        T expo = std::exp(n.val);
        return dual(expo, expo * n.grad);
    }

    friend dual log(const dual& n) {
        T inv = T(1) / n.val;
        return dual(std::log(n.val), inv * n.grad);
    }

    friend dual log10(const dual& n) {
        T inv = T(1) / (n.val * std::log(T(10)));
        return dual(std::log10(n.val), inv * n.grad);
    }

    friend dual log2(const dual& n) {
        T inv = T(1) / (n.val * std::log(T(2)));
        return dual(std::log2(n.val), inv * n.grad);
    }



    // Hyperbolic trigo
    friend dual sinh(const dual& n) {
        T s = std::sinh(n.val);
        T c = std::cosh(n.val);
        return dual(s, n.grad * c);
    }

    friend dual cosh(const dual& n) {
        T c = std::cosh(n.val);
        T s = std::sinh(n.val);
        return dual(c, n.grad * s);
    }

    friend dual tanh(const dual& n) {
        T t = std::tanh(n.val);
        return dual(t, n.grad * (1.0 - t * t));
    }
};


