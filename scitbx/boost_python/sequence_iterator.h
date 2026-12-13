#ifndef SCITBX_BOOST_PYTHON_SEQUENCE_ITERATOR_H
#define SCITBX_BOOST_PYTHON_SEQUENCE_ITERATOR_H

#include <boost/python/object.hpp>
#include <boost/python/extract.hpp>
#include <boost/python/errors.hpp>
#include <boost/python/converter/registered.hpp>

namespace scitbx { namespace boost_python {

  // Iterator over the elements of a wrapped C++ sequence of the exact
  // registered class, yielding a[0], a[1], ... by value while the index
  // is less than a.size(), which is read again at each step.
  template <typename SequenceType>
  struct sequence_iterator
  {
    PyObject_HEAD
    PyObject* sequence;
    SequenceType* array;
    Py_ssize_t index;

    static PyObject*
    make(PyObject* sequence, SequenceType& array)
    {
      sequence_iterator* it = PyObject_New(sequence_iterator, type());
      if (it == 0) return 0;
      Py_INCREF(sequence);
      it->sequence = sequence;
      it->array = &array;
      it->index = 0;
      return (PyObject*) it;
    }

    static void
    dealloc(PyObject* self)
    {
      Py_XDECREF(((sequence_iterator*) self)->sequence);
      PyObject_Del(self);
    }

    static PyObject*
    next(PyObject* self)
    {
      sequence_iterator* it = (sequence_iterator*) self;
      if (it->sequence == 0) return 0;
      try {
        SequenceType const& a = *it->array;
        if (it->index >= Py_ssize_t(a.size())) {
          Py_CLEAR(it->sequence);
          return 0;
        }
        PyObject* result =
          boost::python::incref(boost::python::object(a[it->index]).ptr());
        it->index++;
        return result;
      }
      catch (...) {
        boost::python::handle_exception();
        return 0;
      }
    }

    // As for the builtin sequence iterator: iter(a) with the index as state.
    static PyObject*
    reduce(PyObject* self, PyObject*)
    {
      sequence_iterator* it = (sequence_iterator*) self;
      PyObject* iter = PyDict_GetItemString(PyEval_GetBuiltins(), "iter");
      if (it->sequence == 0) return Py_BuildValue("O(())", iter);
      return Py_BuildValue("O(O)n", iter, it->sequence, it->index);
    }

    static PyObject*
    setstate(PyObject* self, PyObject* state)
    {
      Py_ssize_t index = PyLong_AsSsize_t(state);
      if (index == -1 && PyErr_Occurred()) return 0;
      sequence_iterator* it = (sequence_iterator*) self;
      if (it->sequence != 0) it->index = (index < 0 ? 0 : index);
      Py_RETURN_NONE;
    }

    static PyTypeObject*
    type()
    {
      static PyMethodDef methods[] = {
        {"__reduce__", reduce, METH_NOARGS, 0},
        {"__setstate__", setstate, METH_O, 0},
        {0, 0, 0, 0}
      };
      static PyTypeObject type_object = { PyVarObject_HEAD_INIT(0, 0) };
      static bool ready = false;
      if (!ready) {
        type_object.tp_name = "scitbx_boost_python_sequence_iterator";
        type_object.tp_basicsize = sizeof(sequence_iterator);
        type_object.tp_flags = Py_TPFLAGS_DEFAULT;
        type_object.tp_dealloc = dealloc;
        type_object.tp_iter = PyObject_SelfIter;
        type_object.tp_iternext = next;
        type_object.tp_methods = methods;
        if (PyType_Ready(&type_object) < 0) {
          boost::python::throw_error_already_set();
        }
        ready = true;
      }
      return &type_object;
    }

    // The __iter__ of the wrapped class. Python subclasses use the
    // builtin sequence iterator over their own __getitem__.
    static boost::python::object
    iter(boost::python::object const& self)
    {
      using namespace boost::python;
      PyObject* self_ptr = self.ptr();
      PyObject* it;
      if (   (PyObject*) Py_TYPE(self_ptr)
          == (PyObject*) converter::registered<SequenceType>::converters
               .get_class_object()) {
        it = make(self_ptr, extract<SequenceType&>(self)());
      }
      else {
        it = PySeqIter_New(self_ptr);
      }
      return object(boost::python::handle<>(it));
    }
  };

}} // namespace scitbx::boost_python

#endif // SCITBX_BOOST_PYTHON_SEQUENCE_ITERATOR_H
