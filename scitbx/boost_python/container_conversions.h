#ifndef SCITBX_BOOST_PYTHON_CONTAINER_CONVERSIONS_H
#define SCITBX_BOOST_PYTHON_CONTAINER_CONVERSIONS_H

#include <boost/python/list.hpp>
#include <boost/python/tuple.hpp>
#include <boost/python/extract.hpp>
#include <boost/python/to_python_converter.hpp>
#include <vector>

#if PY_MAJOR_VERSION >= 3
#define IS_PY3K
#endif

namespace scitbx { namespace boost_python { namespace container_conversions {

  template <typename ContainerType>
  struct to_tuple
  {
    static PyObject* convert(ContainerType const& a)
    {
      boost::python::list result;
      typedef typename ContainerType::const_iterator const_iter;
      for(const_iter p=a.begin();p!=a.end();p++) {
        result.append(boost::python::object(*p));
      }
      return boost::python::incref(boost::python::tuple(result).ptr());
    }

    static const PyTypeObject* get_pytype() { return &PyTuple_Type; }
  };

  struct default_policy
  {
    static bool check_convertibility_per_element() { return false; }

    template <typename ContainerType>
    static bool check_size(boost::type<ContainerType>, std::size_t /*sz*/)
    {
      return true;
    }

    template <typename ContainerType>
    static void assert_size(boost::type<ContainerType>, std::size_t /*sz*/) {}

    template <typename ContainerType>
    static void reserve(ContainerType& a, std::size_t sz) {}
  };

  struct fixed_size_policy
  {
    static bool check_convertibility_per_element() { return true; }

    template <typename ContainerType>
    static bool check_size(boost::type<ContainerType>, std::size_t sz)
    {
      return ContainerType::size() == sz;
    }

    template <typename ContainerType>
    static void assert_size(boost::type<ContainerType>, std::size_t sz)
    {
      if (!check_size(boost::type<ContainerType>(), sz)) {
        PyErr_SetString(PyExc_RuntimeError,
          "Insufficient elements for fixed-size array.");
        boost::python::throw_error_already_set();
      }
    }

    template <typename ContainerType>
    static void reserve(ContainerType& /*a*/, std::size_t sz)
    {
      if (sz > ContainerType::size()) {
        PyErr_SetString(PyExc_RuntimeError,
          "Too many elements for fixed-size array.");
        boost::python::throw_error_already_set();
      }
    }

    template <typename ContainerType, typename ValueType>
    static void set_value(ContainerType& a, std::size_t i, ValueType const& v)
    {
      reserve(a, i+1);
      a[i] = v;
    }
  };

  struct variable_capacity_policy : default_policy
  {
    template <typename ContainerType>
    static void reserve(ContainerType& a, std::size_t sz)
    {
      a.reserve(sz);
    }

    template <typename ContainerType, typename ValueType>
    static void set_value(
      ContainerType& a,
      std::size_t
#if !defined(NDEBUG)
      i
#endif
      ,
      ValueType const& v)
    {
      assert(a.size() == i);
      a.push_back(v);
    }
  };

  struct fixed_capacity_policy : variable_capacity_policy
  {
    template <typename ContainerType>
    static bool check_size(boost::type<ContainerType>, std::size_t sz)
    {
      return ContainerType::max_size() >= sz;
    }
  };

  struct linked_list_policy : default_policy
  {
    template <typename ContainerType, typename ValueType>
    static void
    set_value(ContainerType& a, std::size_t /*i*/, ValueType const& v)
    {
      a.push_back(v);
    }
  };

  struct set_policy : default_policy
  {
    template <typename ContainerType, typename ValueType>
    static void
    set_value(ContainerType& a, std::size_t /*i*/, ValueType const& v)
    {
      a.insert(v);
    }
  };

  template <typename ElementType>
  struct element_from_python
  {
    static bool
    convertible(PyObject* obj_ptr)
    {
      return boost::python::extract<ElementType>(obj_ptr).check();
    }

    static ElementType
    get(PyObject* obj_ptr)
    {
      return boost::python::extract<ElementType>(obj_ptr)();
    }
  };

  // A Python float is read directly, as the builtin converter reads it.
  template <>
  struct element_from_python<double>
  {
    static bool
    convertible(PyObject* obj_ptr)
    {
      return PyFloat_CheckExact(obj_ptr)
          || boost::python::extract<double>(obj_ptr).check();
    }

    static double
    get(PyObject* obj_ptr)
    {
      if (PyFloat_CheckExact(obj_ptr)) return PyFloat_AS_DOUBLE(obj_ptr);
      return boost::python::extract<double>(obj_ptr)();
    }
  };

  // scitbx.matrix.rec and the classes of scitbx.matrix derived from it
  // that keep rec's __len__, __getitem__ and __iter__, which read elems.
  // Empty until scitbx.matrix has been imported.
  inline std::vector<PyObject*> const&
  matrix_types()
  {
    static std::vector<PyObject*> types;
    if (!types.empty()) return types;
    static PyObject* module_name =
      PyUnicode_InternFromString("scitbx.matrix");
    PyObject* module = PyDict_GetItem(PyImport_GetModuleDict(), module_name);
    if (!module || !PyModule_Check(module)) return types;
    PyObject* dict = PyModule_GetDict(module);
    PyObject* rec = PyDict_GetItemString(dict, "rec");
    if (!rec || !PyType_Check(rec)) return types;
    const char* names[] = {"__len__", "__getitem__", "__iter__"};
    PyObject* key;
    PyObject* value;
    Py_ssize_t pos = 0;
    while (PyDict_Next(dict, &pos, &key, &value)) {
      if (   !PyType_Check(value)
          || !PyType_IsSubtype((PyTypeObject*) value, (PyTypeObject*) rec)) {
        continue;
      }
      bool same = true;
      for (std::size_t i = 0; i < 3 && same; i++) {
        boost::python::handle<> method(
          boost::python::allow_null(PyObject_GetAttrString(value, names[i])));
        boost::python::handle<> rec_method(
          boost::python::allow_null(PyObject_GetAttrString(rec, names[i])));
        same = method.get() && method.get() == rec_method.get();
      }
      PyErr_Clear();
      if (same) {
        Py_INCREF(value);
        types.push_back(value);
      }
    }
    return types;
  }

  template <typename ContainerType, typename ConversionPolicy>
  struct from_python_sequence
  {
    typedef typename ContainerType::value_type container_element_type;

    from_python_sequence()
    {
      boost::python::converter::registry::push_back(
        &convertible,
        &construct,
        boost::python::type_id<ContainerType>());
    }

    static void* convertible(PyObject* obj_ptr)
    {
      static PyObject* len_name = PyUnicode_InternFromString("__len__");
      static PyObject* getitem_name =
        PyUnicode_InternFromString("__getitem__");
      if (is_list_or_tuple(obj_ptr)) {
        if (ConversionPolicy::check_convertibility_per_element()) {
          if (!ConversionPolicy::check_size(
            boost::type<ContainerType>(),
            PySequence_Fast_GET_SIZE(obj_ptr))) return 0;
          if (!all_items_convertible(obj_ptr)) return 0;
        }
        return obj_ptr;
      }
      boost::python::handle<> elems = matrix_elems(obj_ptr);
      if (elems.get()) {
        if (ConversionPolicy::check_convertibility_per_element()) {
          if (!ConversionPolicy::check_size(
            boost::type<ContainerType>(),
            PySequence_Fast_GET_SIZE(elems.get()))) return 0;
          if (!all_items_convertible(elems.get())) return 0;
        }
        return obj_ptr;
      }
      if (!(   PyList_Check(obj_ptr)
            || PyTuple_Check(obj_ptr)
            || PyIter_Check(obj_ptr)
            || PyRange_Check(obj_ptr)
#ifdef IS_PY3K
            || (   !PyBytes_Check(obj_ptr)
#else
            || (   !PyString_Check(obj_ptr)
#endif
                && !PyUnicode_Check(obj_ptr)
#ifdef IS_PY3K
                && (   Py_TYPE(obj_ptr) == 0
                    || Py_TYPE(Py_TYPE(obj_ptr)) == 0
                    || Py_TYPE(Py_TYPE(obj_ptr))->tp_name == 0
                    || std::strcmp(
                         Py_TYPE(Py_TYPE(obj_ptr))->tp_name,
                         "Boost.Python.class") != 0)
#else
                && (   obj_ptr->ob_type == 0
                    || obj_ptr->ob_type->ob_type == 0
                    || obj_ptr->ob_type->ob_type->tp_name == 0
                    || std::strcmp(
                         obj_ptr->ob_type->ob_type->tp_name,
                         "Boost.Python.class") != 0)
#endif
                && PyObject_HasAttr(obj_ptr, len_name)
                && PyObject_HasAttr(obj_ptr, getitem_name)))) return 0;
      boost::python::handle<> obj_iter(
        boost::python::allow_null(PyObject_GetIter(obj_ptr)));
      if (!obj_iter.get()) { // must be convertible to an iterator
        PyErr_Clear();
        return 0;
      }
      if (ConversionPolicy::check_convertibility_per_element()) {
        int obj_size = PyObject_Length(obj_ptr);
        if (obj_size < 0) { // must be a measurable sequence
          PyErr_Clear();
          return 0;
        }
        if (!ConversionPolicy::check_size(
          boost::type<ContainerType>(), obj_size)) return 0;
        bool is_range = PyRange_Check(obj_ptr);
        std::size_t i=0;
        if (!all_elements_convertible(obj_iter, is_range, i)) return 0;
        if (!is_range) assert(i == obj_size);
      }
      return obj_ptr;
    }

    // Exactly a list or a tuple, whose items are read without an iterator.
    static bool
    is_list_or_tuple(PyObject* obj_ptr)
    {
      return PyList_CheckExact(obj_ptr) || PyTuple_CheckExact(obj_ptr);
    }

    // The elems of an object whose type is one of matrix_types(), if it is
    // exactly a list or a tuple, otherwise a null handle.
    static boost::python::handle<>
    matrix_elems(PyObject* obj_ptr)
    {
      static PyObject* elems_name = PyUnicode_InternFromString("elems");
      boost::python::handle<> elems;
      if (PyList_Check(obj_ptr) || PyTuple_Check(obj_ptr)) return elems;
      std::vector<PyObject*> const& types = matrix_types();
      for (std::size_t i = 0; i < types.size(); i++) {
        if ((PyObject*) Py_TYPE(obj_ptr) != types[i]) continue;
        elems = boost::python::handle<>(
          boost::python::allow_null(PyObject_GetAttr(obj_ptr, elems_name)));
        if (!elems.get()) PyErr_Clear();
        else if (!is_list_or_tuple(elems.get())) elems.reset();
        break;
      }
      return elems;
    }

    // The size is read again for each item, as a list iterator does.
    static bool
    all_items_convertible(PyObject* obj_ptr)
    {
      for (Py_ssize_t i = 0; i < PySequence_Fast_GET_SIZE(obj_ptr); i++) {
        boost::python::handle<> item(
          boost::python::borrowed(PySequence_Fast_GET_ITEM(obj_ptr, i)));
        if (!element_from_python<container_element_type>::convertible(
          item.get())) return false;
      }
      return true;
    }

    // This loop factored out by Achim Domma to avoid Visual C++
    // Internal Compiler Error.
    static bool
    all_elements_convertible(
      boost::python::handle<>& obj_iter,
      bool is_range,
      std::size_t& i)
    {
      for(;;i++) {
        boost::python::handle<> py_elem_hdl(
          boost::python::allow_null(PyIter_Next(obj_iter.get())));
        if (PyErr_Occurred()) {
          PyErr_Clear();
          return false;
        }
        if (!py_elem_hdl.get()) break; // end of iteration
        boost::python::object py_elem_obj(py_elem_hdl);
        boost::python::extract<container_element_type>
          elem_proxy(py_elem_obj);
        if (!elem_proxy.check()) return false;
        if (is_range) break; // in a range all elements are of the same type
      }
      return true;
    }

    static void construct(
      PyObject* obj_ptr,
      boost::python::converter::rvalue_from_python_stage1_data* data)
    {
      void* storage = (
        (boost::python::converter::rvalue_from_python_storage<ContainerType>*)
          data)->storage.bytes;
      new (storage) ContainerType();
      data->convertible = storage;
      ContainerType& result = *((ContainerType*)storage);
      std::size_t i=0;
      boost::python::handle<> items;
      if (is_list_or_tuple(obj_ptr)) {
        items = boost::python::handle<>(boost::python::borrowed(obj_ptr));
      }
      else {
        items = matrix_elems(obj_ptr);
      }
      if (items.get()) {
        PyObject* seq = items.get();
        for (; i < std::size_t(PySequence_Fast_GET_SIZE(seq)); i++) {
          boost::python::handle<> item(
            boost::python::borrowed(PySequence_Fast_GET_ITEM(seq, i)));
          ConversionPolicy::set_value(result, i,
            element_from_python<container_element_type>::get(item.get()));
        }
        ConversionPolicy::assert_size(boost::type<ContainerType>(), i);
        return;
      }
      boost::python::handle<> obj_iter(PyObject_GetIter(obj_ptr));
      for(;;i++) {
        boost::python::handle<> py_elem_hdl(
          boost::python::allow_null(PyIter_Next(obj_iter.get())));
        if (PyErr_Occurred()) boost::python::throw_error_already_set();
        if (!py_elem_hdl.get()) break; // end of iteration
        boost::python::object py_elem_obj(py_elem_hdl);
        boost::python::extract<container_element_type> elem_proxy(py_elem_obj);
        ConversionPolicy::set_value(result, i, elem_proxy());
      }
      ConversionPolicy::assert_size(boost::type<ContainerType>(), i);
    }
  };

  template <typename ContainerType>
  struct to_tuple_mapping
  {
    to_tuple_mapping() {
      boost::python::to_python_converter<
        ContainerType,
        to_tuple<ContainerType>
#ifdef BOOST_PYTHON_SUPPORTS_PY_SIGNATURES
        , true
#endif
        >();
    }
  };

  template <typename ContainerType, typename ConversionPolicy>
  struct tuple_mapping : to_tuple_mapping<ContainerType>
  {
    tuple_mapping() {
      from_python_sequence<
        ContainerType,
        ConversionPolicy>();
    }
  };

  template <typename ContainerType>
  struct tuple_mapping_fixed_size
  {
    tuple_mapping_fixed_size() {
      tuple_mapping<
        ContainerType,
        fixed_size_policy>();
    }
  };

  template <typename ContainerType>
  struct tuple_mapping_fixed_capacity
  {
    tuple_mapping_fixed_capacity() {
      tuple_mapping<
        ContainerType,
        fixed_capacity_policy>();
    }
  };

  template <typename ContainerType>
  struct tuple_mapping_variable_capacity
  {
    tuple_mapping_variable_capacity() {
      tuple_mapping<
        ContainerType,
        variable_capacity_policy>();
    }
  };

  template <typename ContainerType>
  struct tuple_mapping_set
  {
    tuple_mapping_set() {
      tuple_mapping<
        ContainerType,
        set_policy>();
    }
  };

}}} // namespace scitbx::boost_python::container_conversions

#endif // SCITBX_BOOST_PYTHON_CONTAINER_CONVERSIONS_H
